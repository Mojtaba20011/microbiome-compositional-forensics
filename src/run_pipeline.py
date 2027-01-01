"""Unified CLI runner for microbiome-compositional-forensics (v2.0.0).

Supports two modes:
  1. --mode benchmark: Runs the 3-cohort benchmark pipeline (auto-detects native Linux vs Windows+WSL2).
  2. --mode generic --config <yaml> --out-dir <dir>: Validates and audits any custom feature table +
     metadata TSV using pure Python compositional methods (CLR PCA, Aitchison/Bray-Curtis checks,
     CLR-OLS with HC3 robust SEs, LinDA mode-bias correction, Freedman-Lane null calibration,
     contamination proxy audit) and writes CSV/JSON/HTML + run_manifest.json.
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import html
import json
import os
import platform
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from sklearn.decomposition import PCA

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from microbiome_utils import aitchison_distance_matrix, clr_transform, read_tsv_universal_newlines  # noqa: E402
from validate_inputs import load_config, validate_generic_inputs  # noqa: E402


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _to_wsl_path(win_path: Path) -> str:
    posix = win_path.resolve().as_posix()
    if len(posix) >= 2 and posix[1] == ":":
        return f"/mnt/{posix[0].lower()}{posix[2:]}"
    return posix


def _run_r_script(script_rel: str, extra_args: List[str] | None = None) -> None:
    extra = extra_args or []
    script_path = REPO_ROOT / script_rel
    blas_env = ["env", "OPENBLAS_NUM_THREADS=1", "OMP_NUM_THREADS=1", "MKL_NUM_THREADS=1"]
    if os.name == "nt":
        wsl_distro = os.environ.get("WSL_DISTRO", "Ubuntu-24.04")
        r_conda_env = os.environ.get("R_CONDA_ENV", "microbiome-r")
        rscript_bin = os.environ.get("WSL_RSCRIPT_BIN")
        if rscript_bin:
            cmd = ["wsl", "-d", wsl_distro, "--"] + blas_env + [rscript_bin, _to_wsl_path(script_path), "--repo-root", "."] + extra
        else:
            cmd = (
                ["wsl", "-d", wsl_distro, "--"]
                + blas_env
                + ["micromamba", "run", "-n", r_conda_env, "Rscript", _to_wsl_path(script_path), "--repo-root", "."]
                + extra
            )
    else:
        cmd = blas_env + ["Rscript", str(script_path), "--repo-root", str(REPO_ROOT)] + extra
    print("[RUN]", " ".join(cmd))
    res = subprocess.run(cmd, cwd=str(REPO_ROOT), check=False)
    if res.returncode != 0:
        raise RuntimeError(f"R script failed ({res.returncode}): {script_rel}")


def _bh_adjust(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=np.float64)
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1, dtype=np.float64)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n, dtype=np.float64)
    out[order] = np.clip(ranked, 0.0, 1.0)
    return out


def _linda_mode_bias(betas: np.ndarray) -> float:
    b = betas[np.isfinite(betas)]
    if len(b) < 5 or np.std(b) == 0:
        return 0.0
    kde = stats.gaussian_kde(b)
    grid = np.linspace(b.min(), b.max(), 512)
    return float(grid[int(np.argmax(kde(grid)))])


def run_benchmark(b_fast: int, b_heavy: int) -> int:
    py = sys.executable
    for script in ("src/00b_stage0_5_env_and_inspect.py", "src/01_metadata_forensics.py"):
        print(f"[RUN] {py} {script}")
        if subprocess.call([py, str(REPO_ROOT / script)], cwd=str(REPO_ROOT)) != 0:
            raise RuntimeError(f"Python stage failed: {script}")

    _run_r_script("src/02_beta_diversity_and_dispersion.R")
    _run_r_script("src/03_compositional_da_and_nulls.R", ["--b-fast", str(b_fast), "--b-heavy", str(b_heavy)])
    _run_r_script("src/04_decontam_kitome_audit.R")
    _run_r_script("src/05b_perturbation_battery.R")

    for script in ("src/05_hypothesis_audit_and_figures.py", "src/06_build_report.py"):
        print(f"[RUN] {py} {script}")
        if subprocess.call([py, str(REPO_ROOT / script)], cwd=str(REPO_ROOT)) != 0:
            raise RuntimeError(f"Python stage failed: {script}")
    return 0


def run_generic(config_path: Path, out_dir: Path) -> int:
    val = validate_generic_inputs(config_path)
    if not val.ok:
        print("[FAIL] Input validation failed:", file=sys.stderr)
        for err in val.errors:
            print(f"  - {err}", file=sys.stderr)
        return 1
    for warn in val.warnings:
        print(f"[WARN] {warn}")

    cfg = load_config(config_path)
    base_dir = config_path.resolve().parent
    out_dir.mkdir(parents=True, exist_ok=True)
    seed = int(cfg.get("seed", 42))
    np.random.seed(seed)

    inp = cfg["input"]
    meta_cfg = cfg["metadata"]
    ctrl_cfg = cfg.get("controls", {})
    analysis_cfg = cfg.get("analysis", {})
    params_cfg = cfg.get("parameters", {})

    sample_id_col = str(meta_cfg.get("sample_id", "sample_id"))
    cond_col = str(meta_cfg["condition"])
    ref_level = str(meta_cfg.get("reference_level", "control"))
    case_level = str(meta_cfg.get("case_level", "case"))
    site_col = meta_cfg.get("site")
    covariates = list(meta_cfg.get("covariates") or [])
    neg_col = ctrl_cfg.get("negative_control")
    dna_col = ctrl_cfg.get("dna_concentration")
    prev_cut = float(params_cfg.get("prevalence_cutoff", 0.10))
    pseudo = float(params_cfg.get("clr_pseudocount", 0.5))
    b_null = int(params_cfg.get("b_fast_null", 200))

    counts_path = (base_dir / inp["counts"]).resolve() if not Path(inp["counts"]).is_absolute() else Path(inp["counts"])
    meta_path = (base_dir / inp["metadata"]).resolve() if not Path(inp["metadata"]).is_absolute() else Path(inp["metadata"])
    tax_path = None
    if inp.get("taxonomy"):
        tax_path = (base_dir / inp["taxonomy"]).resolve() if not Path(inp["taxonomy"]).is_absolute() else Path(inp["taxonomy"])

    counts_df = read_tsv_universal_newlines(counts_path)
    meta_df = read_tsv_universal_newlines(meta_path)
    counts_df[sample_id_col] = counts_df[sample_id_col].astype(str).str.strip()
    meta_df[sample_id_col] = meta_df[sample_id_col].astype(str).str.strip()
    counts_df = counts_df.set_index(sample_id_col)
    meta_df = meta_df.set_index(sample_id_col).loc[counts_df.index]

    # Identify biological samples vs negative controls
    if neg_col and neg_col in meta_df.columns:
        is_blank = meta_df[neg_col].astype(str).str.lower().isin(["true", "1", "yes", "blank", "control"])
    else:
        is_blank = pd.Series(False, index=meta_df.index)

    bio_idx = ~is_blank
    bio_counts = counts_df.loc[bio_idx].astype(np.float64)
    bio_meta = meta_df.loc[bio_idx].copy()

    prev = (bio_counts > 0).mean(axis=0)
    keep_feats = prev[prev >= prev_cut].index.tolist()
    bio_filt = bio_counts[keep_feats]
    clr_mat = clr_transform(bio_filt.to_numpy(dtype=np.float64), pseudocount=pseudo)

    # 1. Beta-diversity summary (Aitchison PCA)
    beta_summary: Dict[str, Any] = {}
    if analysis_cfg.get("beta_diversity", True):
        pca = PCA(n_components=2, random_state=seed)
        pcs = pca.fit_transform(clr_mat)
        dmat = aitchison_distance_matrix(bio_filt.to_numpy(dtype=np.float64), pseudocount=pseudo)
        cond_vals = bio_meta[cond_col].astype(str).to_numpy()
        centroids = {}
        disp_means = {}
        for grp in sorted(set(cond_vals)):
            gmask = cond_vals == grp
            centroids[grp] = clr_mat[gmask].mean(axis=0)
            disp_means[grp] = round(float(np.mean(np.linalg.norm(clr_mat[gmask] - centroids[grp], axis=1))), 4)
        beta_summary = {
            "n_samples": int(len(bio_meta)),
            "n_features_tested": int(len(keep_feats)),
            "aitchison_pca_var_pc1_pc2": [round(float(x), 4) for x in pca.explained_variance_ratio_],
            "mean_dist_to_centroid_by_condition": disp_means,
            "mean_pairwise_aitchison": round(float(dmat[np.triu_indices_from(dmat, k=1)].mean()), 4),
        }
        ord_out = pd.DataFrame({
            "sample_id": bio_meta.index,
            "condition": cond_vals,
            "pc1": pcs[:, 0],
            "pc2": pcs[:, 1],
        })
        ord_out.to_csv(out_dir / "beta_ordination.csv", index=False)

    # 2. Differential abundance (CLR-OLS + HC3 robust SE + LinDA mode correction)
    da_rows: List[Dict[str, Any]] = []
    null_summary: Dict[str, Any] = {}
    if analysis_cfg.get("differential_abundance", True):
        cond_series = bio_meta[cond_col].astype(str)
        if ref_level not in set(cond_series):
            ref_level = sorted(set(cond_series))[0]
        if case_level not in set(cond_series):
            candidates = [x for x in sorted(set(cond_series)) if x != ref_level]
            case_level = candidates[0]

        df_x = pd.DataFrame(index=bio_meta.index)
        df_x["is_case"] = (cond_series == case_level).astype(float)
        if site_col and site_col in bio_meta.columns and bio_meta[site_col].nunique() > 1:
            dummies = pd.get_dummies(bio_meta[site_col].astype(str), prefix="site", drop_first=True, dtype=float)
            df_x = pd.concat([df_x, dummies], axis=1)
        for cov in covariates:
            if cov in bio_meta.columns:
                if pd.api.types.is_numeric_dtype(bio_meta[cov]):
                    df_x[cov] = pd.to_numeric(bio_meta[cov], errors="coerce").fillna(bio_meta[cov].median())
                else:
                    dummies = pd.get_dummies(bio_meta[cov].astype(str), prefix=cov, drop_first=True, dtype=float)
                    df_x = pd.concat([df_x, dummies], axis=1)

        X_full = sm.add_constant(df_x, has_constant="add")
        case_idx = list(X_full.columns).index("is_case")
        ef_list, se_ols_list, p_ols_list, se_hc3_list, p_hc3_list = [], [], [], [], []
        for j in range(len(keep_feats)):
            model = sm.OLS(clr_mat[:, j], X_full.to_numpy(dtype=np.float64)).fit()
            rob = model.get_robustcov_results(cov_type="HC3")
            ef_list.append(float(model.params[case_idx]))
            se_ols_list.append(float(model.bse[case_idx]))
            p_ols_list.append(float(model.pvalues[case_idx]))
            se_hc3_list.append(float(rob.bse[case_idx]))
            p_hc3_list.append(float(rob.pvalues[case_idx]))

        ef_arr = np.array(ef_list)
        se_ols_arr = np.array(se_ols_list)
        p_ols_arr = np.array(p_ols_list)
        q_ols_arr = _bh_adjust(p_ols_arr)
        p_hc3_arr = np.array(p_hc3_list)
        q_hc3_arr = _bh_adjust(p_hc3_arr)
        bias = _linda_mode_bias(ef_arr)
        df_resid = max(1, len(bio_meta) - X_full.shape[1])
        ef_linda = ef_arr - bias
        p_linda = 2.0 * stats.t.sf(np.abs(ef_linda / se_ols_arr), df=df_resid)
        q_linda = _bh_adjust(p_linda)

        for j, feat in enumerate(keep_feats):
            da_rows.append({
                "taxon_id": feat,
                "contrast": f"{case_level}_vs_{ref_level}",
                "clr_effect": round(float(ef_arr[j]), 5),
                "se_ols": round(float(se_ols_arr[j]), 5),
                "p_ols": float(p_ols_arr[j]),
                "q_ols": float(q_ols_arr[j]),
                "se_hc3": round(float(se_hc3_list[j]), 5),
                "p_hc3": float(p_hc3_arr[j]),
                "q_hc3": float(q_hc3_arr[j]),
                "linda_effect": round(float(ef_linda[j]), 5),
                "linda_p": float(p_linda[j]),
                "linda_q": float(q_linda[j]),
            })
        da_df = pd.DataFrame(da_rows).sort_values("q_hc3")
        da_df.to_csv(out_dir / "differential_abundance.csv", index=False)

        # Freedman-Lane null calibration (within site if available)
        if analysis_cfg.get("null_calibration", True):
            X_red = X_full.drop(columns=["is_case"]).to_numpy(dtype=np.float64)
            X_f = X_full.to_numpy(dtype=np.float64)
            coef_r, _, _, _ = np.linalg.lstsq(X_red, clr_mat, rcond=None)
            yhat_r = X_red @ coef_r
            res_r = clr_mat - yhat_r
            xtx_inv = np.linalg.inv(X_f.T @ X_f)
            rng = np.random.default_rng(seed)
            sites_arr = bio_meta[site_col].astype(str).to_numpy() if (site_col and site_col in bio_meta.columns) else None
            fprs, fdr_hits = [], []
            for _ in range(b_null):
                if sites_arr is not None:
                    perm = np.arange(len(bio_meta))
                    for sv in np.unique(sites_arr):
                        idx_s = np.where(sites_arr == sv)[0]
                        perm[idx_s] = rng.permutation(idx_s)
                else:
                    perm = rng.permutation(len(bio_meta))
                Y_star = yhat_r + res_r[perm]
                coef_f = xtx_inv @ (X_f.T @ Y_star)
                resid_f = Y_star - (X_f @ coef_f)
                sigma2 = np.sum(resid_f**2, axis=0) / df_resid
                se_f = np.sqrt(sigma2 * xtx_inv[case_idx, case_idx])
                p_f = 2.0 * stats.t.sf(np.abs(coef_f[case_idx] / se_f), df=df_resid)
                q_f = _bh_adjust(p_f)
                fprs.append(float(np.mean(p_f < 0.05)))
                fdr_hits.append(int(np.sum(q_f < 0.05)))
            null_summary = {
                "null_scheme": "freedman_lane_within_site" if sites_arr is not None else "freedman_lane_global",
                "B": b_null,
                "mean_fpr_p05": round(float(np.mean(fprs)), 4),
                "median_fdr05_hits": float(np.median(fdr_hits)),
                "fwer_fdr05": round(float(np.mean(np.array(fdr_hits) > 0)), 4),
            }

    # 3. Contamination proxy screening (when blanks / DNA concentration available)
    contam_summary: Dict[str, Any] = {"enabled": bool(analysis_cfg.get("contamination_audit", False))}
    if analysis_cfg.get("contamination_audit", False):
        n_blanks = int(is_blank.sum())
        contam_summary["n_blanks"] = n_blanks
        contam_summary["prevalence_screen_available"] = n_blanks >= 2
        flagged_blank: List[str] = []
        if n_blanks >= 1:
            rel_all = counts_df.div(counts_df.sum(axis=1), axis=0).fillna(0.0)
            blank_prev = (counts_df.loc[is_blank] > 0).mean(axis=0)
            bio_prev = (counts_df.loc[bio_idx] > 0).mean(axis=0)
            blank_rel = rel_all.loc[is_blank].mean(axis=0)
            bio_rel = rel_all.loc[bio_idx].mean(axis=0)
            prev_flag = (blank_prev > bio_prev) & (blank_prev > 0)
            abund_flag = (blank_rel > 2.0 * bio_rel) & (blank_rel > 0.01)
            flagged_blank = sorted(counts_df.columns[prev_flag | abund_flag].tolist())
        contam_summary["blank_enriched_taxa"] = flagged_blank
        if dna_col and dna_col in meta_df.columns:
            dna_bio = pd.to_numeric(bio_meta[dna_col], errors="coerce")
            valid = dna_bio.notna() & (dna_bio > 0)
            if valid.sum() >= 5:
                rel_bio = bio_counts.div(bio_counts.sum(axis=1), axis=0)
                neg_corr_taxa = []
                for col in keep_feats:
                    rho, pv = stats.spearmanr(dna_bio[valid], rel_bio.loc[valid, col])
                    if np.isfinite(rho) and rho < -0.5 and pv < 0.05:
                        neg_corr_taxa.append(col)
                contam_summary["dna_inverse_corr_candidates"] = sorted(neg_corr_taxa)

    # Write manifest & summary JSON + compact HTML
    manifest = {
        "schema_version": "3.0",
        "mode": "generic",
        "generated_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "seed": seed,
        "python_version": platform.python_version(),
        "config_path": str(config_path),
        "input_sha256": {
            "counts": _sha256_file(counts_path),
            "metadata": _sha256_file(meta_path),
            "taxonomy": _sha256_file(tax_path) if tax_path else None,
        },
        "validation_summary": val.summary,
        "validation_warnings": val.warnings,
        "beta_summary": beta_summary,
        "n_da_fdr05_hc3": sum(1 for r in da_rows if r["q_hc3"] < 0.05),
        "n_da_fdr05_linda": sum(1 for r in da_rows if r["linda_q"] < 0.05),
        "null_summary": null_summary,
        "contamination_summary": contam_summary,
    }
    (out_dir / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    # Minimal DocOnce-styled report.html
    top_rows = "".join(
        f"<tr><td><code>{html.escape(r['taxon_id'])}</code></td>"
        f"<td class='num'><code>{r['clr_effect']:.3f}</code></td>"
        f"<td class='num'><code>{r['q_ols']:.3e}</code></td>"
        f"<td class='num'><code>{r['q_hc3']:.3e}</code></td>"
        f"<td class='num'><code>{r['linda_q']:.3e}</code></td></tr>"
        for r in sorted(da_rows, key=lambda x: x["q_hc3"])[:15]
    )
    html_doc = (
        "<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'>"
        "<title>Generic Microbiome Compositional Audit</title>"
        "<style>body{font-family:Georgia,serif;background:#e7e7e7;color:#4f4f4f;padding:28px}"
        ".page{max-width:760px;margin:0 auto}h1,h2{font-family:Helvetica,Arial,sans-serif;color:#222}"
        "table{width:100%;border-collapse:collapse;background:#f8f8f8;border:2px solid #d4d4d4;font-size:.82em}"
        "th,td{border:1px solid #d4d4d4;padding:6px 8px}td.num{text-align:right}"
        "code{background:transparent;border:none;padding:0;font-family:Consolas,monospace}</style></head>"
        f"<body><div class='page'><h1>Generic Microbiome Audit Report</h1>"
        f"<p><strong>Samples:</strong> <code>{val.summary['n_samples_overlap']}</code> &middot; "
        f"<strong>Features tested:</strong> <code>{len(keep_feats)}</code> &middot; "
        f"<strong>HC3 FDR&lt;0.05 hits:</strong> <code>{manifest['n_da_fdr05_hc3']}</code> &middot; "
        f"<strong>LinDA FDR&lt;0.05 hits:</strong> <code>{manifest['n_da_fdr05_linda']}</code></p>"
        f"<h2>Top Features (CLR-OLS / HC3 / LinDA)</h2>"
        f"<table><thead><tr><th>Taxon</th><th>CLR Effect</th><th>q (OLS)</th><th>q (HC3)</th><th>q (LinDA)</th></tr></thead>"
        f"<tbody>{top_rows}</tbody></table></div></body></html>\n"
    )
    (out_dir / "report.html").write_text(html_doc, encoding="utf-8")
    print(f"[OK] Generic audit complete -> {out_dir}")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Unified pipeline CLI for microbiome-compositional-forensics.")
    parser.add_argument("--mode", choices=["benchmark", "generic"], default="benchmark")
    parser.add_argument("--config", type=Path, default=REPO_ROOT / "config" / "default_config.yaml")
    parser.add_argument("--out-dir", type=Path, default=REPO_ROOT / "results" / "demo_generic_audit")
    parser.add_argument("--b-fast", type=int, default=500)
    parser.add_argument("--b-heavy", type=int, default=100)
    args = parser.parse_args()

    if args.mode == "benchmark":
        return run_benchmark(b_fast=args.b_fast, b_heavy=args.b_heavy)
    return run_generic(config_path=args.config, out_dir=args.out_dir)


if __name__ == "__main__":
    raise SystemExit(main())
