"""Stage 0.5 preflight: invoke WSL2 RData exporter, verify scales & RAM budget."""

from __future__ import annotations

import datetime as dt
import json
import os
import platform
import subprocess
import sys
from pathlib import Path
from typing import Dict

import numpy as np
import pandas as pd
import psutil

REPO_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = REPO_ROOT / "data" / "raw"
PROC_DIR = REPO_ROOT / "data" / "processed"
AUDIT_DIR = REPO_ROOT / "results" / "audits"
MANIFEST_PATH = RAW_DIR / "manifest_sha256.json"
R_EXPORT_SCRIPT = REPO_ROOT / "src" / "01b_export_rdata_tables.R"
R_SUMMARY_JSON = AUDIT_DIR / "rdata_export_summary.json"
PREFLIGHT_JSON = AUDIT_DIR / "stage0_5_preflight.json"

SEED = 42
RAM_BUDGET_GIB = 10.0

sys.path.insert(0, str(REPO_ROOT / "src"))
from microbiome_utils import read_tsv_universal_newlines  # noqa: E402


def to_wsl_path(win_path: Path) -> str:
    """Convert a Windows path dynamically to a WSL /mnt/<drive>/... path."""
    resolved = win_path.resolve()
    posix = resolved.as_posix()
    if len(posix) >= 2 and posix[1] == ":":
        drive = posix[0].lower()
        return f"/mnt/{drive}{posix[2:]}"
    return posix


def run_r_export() -> None:
    if os.name == "nt":
        wsl_script = to_wsl_path(R_EXPORT_SCRIPT)
        wsl_root = to_wsl_path(REPO_ROOT)
        wsl_distro = os.environ.get("WSL_DISTRO", "Ubuntu-24.04")
        r_conda_env = os.environ.get("R_CONDA_ENV", "microbiome-r")
        micromamba_bin = os.environ.get("MICROMAMBA_BIN", "micromamba")
        cmd = [
            "wsl",
            "-d",
            wsl_distro,
            "--",
            "bash",
            "-lc",
            f'PATH="$HOME/.local/bin:$PATH" {micromamba_bin} run -n {r_conda_env} Rscript "{wsl_script}" --repo-root "{wsl_root}"',
        ]
    else:
        cmd = ["Rscript", str(R_EXPORT_SCRIPT), "--repo-root", str(REPO_ROOT)]
    print("[RUN]", " ".join(cmd))
    res = subprocess.run(cmd, check=False, capture_output=True, text=True)
    if res.stdout:
        print(res.stdout.strip())
    if res.returncode != 0:
        if res.stderr:
            print(res.stderr.strip(), file=sys.stderr)
        raise RuntimeError(f"01b_export_rdata_tables.R failed with exit code {res.returncode}")


def inspect_shared_matrix(path: Path) -> Dict[str, object]:
    df = pd.read_csv(path, sep="\t", low_memory=False)
    unnamed_cols = [c for c in df.columns if str(c).startswith("Unnamed:")]
    if unnamed_cols:
        # Classic mothur .shared files often end with a trailing tab producing an all-NaN Unnamed column.
        df = df.drop(columns=[c for c in unnamed_cols if df[c].isna().all()])
    otu_cols = [c for c in df.columns if c not in ("label", "Group", "numOtus")]
    mat = df[otu_cols].to_numpy(dtype=np.float64)
    n_nan = int(np.isnan(mat).sum())
    all_finite = bool(np.all(np.isfinite(mat)))
    row_sums = np.nansum(mat, axis=1)
    all_nonneg = bool(np.all(mat[np.isfinite(mat)] >= 0))
    all_int = bool(all_finite and np.all(mat == np.floor(mat)))
    return {
        "file": path.name,
        "n_samples": int(len(df)),
        "n_otus": int(len(otu_cols)),
        "dropped_trailing_empty_cols": int(len(unnamed_cols)),
        "n_nan": n_nan,
        "total_reads": int(np.nansum(mat)),
        "min_lib_size": int(row_sums.min()),
        "median_lib_size": float(np.median(row_sums)),
        "max_lib_size": int(row_sums.max()),
        "all_finite": all_finite,
        "all_nonnegative": all_nonneg,
        "all_integer": all_int,
    }


def main() -> int:
    np.random.seed(SEED)
    AUDIT_DIR.mkdir(parents=True, exist_ok=True)
    PROC_DIR.mkdir(parents=True, exist_ok=True)

    if not MANIFEST_PATH.exists():
        raise FileNotFoundError(f"Missing Stage 0 manifest: {MANIFEST_PATH}")
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))

    # 1. Export Cohort B & C phyloseq objects via WSL2 microbiome-r
    run_r_export()
    rdata_summary = json.loads(R_SUMMARY_JSON.read_text(encoding="utf-8"))

    # 2. Inspect Baxter GLNE007 raw files
    baxter_dir = RAW_DIR / "baxter_glne007"
    meta_raw_bytes = (baxter_dir / "metadata.tsv").read_bytes()
    meta_df = read_tsv_universal_newlines(baxter_dir / "metadata.tsv")
    raw_shared = inspect_shared_matrix(baxter_dir / "glne007.final.an.unique_list.shared")
    sub_shared = inspect_shared_matrix(
        baxter_dir / "glne007.final.an.unique_list.0.03.subsample.0.03.filter.shared"
    )
    tax_df = pd.read_csv(baxter_dir / "glne007.final.an.unique_list.0.03.cons.taxonomy", sep="\t")
    sra_df = pd.read_csv(baxter_dir / "glne007.files", sep="\t", header=None, names=["sample", "r1", "r2"])

    # 3. Verify exported Davis & Karstens TSV matrices in Python
    davis_counts = pd.read_csv(PROC_DIR / "davis_oral_counts.tsv", sep="\t")
    karstens_counts = pd.read_csv(PROC_DIR / "karstens_mock_counts.tsv", sep="\t")

    def quick_tsv_check(df: pd.DataFrame, name: str) -> Dict[str, object]:
        cols = [c for c in df.columns if c != "sample_id"]
        mat = df[cols].to_numpy(dtype=np.float64)
        rs = mat.sum(axis=1)
        return {
            "cohort": name,
            "n_samples": int(len(df)),
            "n_taxa": int(len(cols)),
            "total_reads": int(mat.sum()),
            "min_lib_size": int(rs.min()),
            "median_lib_size": float(np.median(rs)),
            "max_lib_size": int(rs.max()),
            "all_integer": bool(np.all(np.isfinite(mat)) and np.all(mat == np.floor(mat))),
            "all_nonnegative": bool(np.all(mat >= 0)),
        }

    davis_chk = quick_tsv_check(davis_counts, "davis_oral")
    karstens_chk = quick_tsv_check(karstens_counts, "karstens_mock")

    peak_rss_gib = float(psutil.Process().memory_info().rss / (1024**3))
    blockers = []
    for label, stats in [
        ("baxter_raw", raw_shared),
        ("baxter_sub", sub_shared),
        ("davis_oral", davis_chk),
        ("karstens_mock", karstens_chk),
    ]:
        if not (stats["all_integer"] and stats["all_nonnegative"]):
            blockers.append({"code": f"BAD_SCALE_{label.upper()}", "message": f"{label} failed integer/non-negative check"})
    if peak_rss_gib > RAM_BUDGET_GIB:
        blockers.append({"code": "RAM_BUDGET_EXCEEDED", "message": f"Peak RSS {peak_rss_gib:.4f} GiB > {RAM_BUDGET_GIB} GiB"})

    out = {
        "schema_version": "3.0",
        "stage": "00b_stage0_5_preflight",
        "generated_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "seed": SEED,
        "python_version": platform.python_version(),
        "r_version": rdata_summary.get("r_version"),
        "manifest_total_files": int(manifest["total_files"]),
        "manifest_total_bytes": int(manifest["total_bytes"]),
        "peak_rss_gib": round(peak_rss_gib, 4),
        "ram_budget_gib": RAM_BUDGET_GIB,
        "severity_counts": {
            "BLOCKER": len(blockers),
            "MAJOR": 0,
            "MINOR": 0,
        },
        "blockers": blockers,
        "baxter_glne007": {
            "metadata_rows": int(len(meta_df)),
            "metadata_cols": int(meta_df.shape[1]),
            "metadata_raw_cr_count": int(meta_raw_bytes.count(b"\r")),
            "metadata_raw_lf_count": int(meta_raw_bytes.count(b"\n")),
            "taxonomy_rows": int(len(tax_df)),
            "sra_map_rows": int(len(sra_df)),
            "raw_shared": raw_shared,
            "subsampled_shared": sub_shared,
        },
        "davis_oral": {
            "tsv_check": davis_chk,
            "rdata_summary": rdata_summary["cohorts"]["davis_oral"],
        },
        "karstens_mock": {
            "tsv_check": karstens_chk,
            "rdata_summary": rdata_summary["cohorts"]["karstens_mock"],
        },
    }

    PREFLIGHT_JSON.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"[OK] Wrote {PREFLIGHT_JSON} | Peak RSS: {peak_rss_gib:.4f} GiB | Blockers: {len(blockers)}")
    return 1 if blockers else 0


if __name__ == "__main__":
    raise SystemExit(main())
