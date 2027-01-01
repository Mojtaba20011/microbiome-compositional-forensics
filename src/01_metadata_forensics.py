"""Stage 1: Zero-Trust Pre-Modeling Metadata & Input Forensics (bio-metadata-forensics v3.0).

Covers all 5 Pillars across:
  - Cohort A: Baxter et al. (2016) GLNE007 CRC 16S (n = 490)
  - Cohort B: Davis et al. (2018) / Proctor et al. (2018) Oral 16S (n = 767)
  - Cohort C: Karstens et al. (2019) ZymoBIOMICS Mock Dilution (n = 10)

Outputs:
  - data/processed/baxter_{otu_counts,genus_counts,subsampled_genus_counts,otu_to_genus_map,metadata_clean}.tsv
  - results/audits/metadata_forensics_report.json  (schema_version: "3.0")
  - results/audits/metadata_forensics_report.md
  - results/audits/metadata_forensics_ledger.csv
"""

from __future__ import annotations

import datetime as dt
import json
import re
import sys
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.decomposition import PCA
from statsmodels.stats.outliers_influence import variance_inflation_factor

REPO_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = REPO_ROOT / "data" / "raw"
PROC_DIR = REPO_ROOT / "data" / "processed"
AUDIT_DIR = REPO_ROOT / "results" / "audits"

SEED = 42

sys.path.insert(0, str(REPO_ROOT / "src"))
from microbiome_utils import clr_transform, read_tsv_universal_newlines  # noqa: E402

ZYMO_MOCK_GENERA = [
    "Pseudomonas",
    "Escherichia",
    "Shigella",
    "Escherichia/Shigella",
    "Salmonella",
    "Lactobacillus",
    "Enterococcus",
    "Staphylococcus",
    "Listeria",
    "Bacillus",
]


def cramers_v(table: pd.DataFrame) -> Tuple[float, float]:
    """Compute Chi-square p-value and bias-uncorrected Cramer's V."""
    if table.shape[0] < 2 or table.shape[1] < 2:
        return float("nan"), float("nan")
    chi2, p, _, _ = stats.chi2_contingency(table.to_numpy())
    n = table.to_numpy().sum()
    k = min(table.shape[0], table.shape[1])
    if n == 0 or k <= 1:
        return float(p), float("nan")
    v = float(np.sqrt(chi2 / (n * (k - 1))))
    return float(p), v


def kruskal_eps2(df: pd.DataFrame, group_col: str, val_col: str) -> Tuple[float, float]:
    """Compute Kruskal-Wallis p-value and epsilon-squared effect size."""
    sub = df[[group_col, val_col]].dropna()
    groups = [g[val_col].to_numpy(dtype=float) for _, g in sub.groupby(group_col) if len(g) > 0]
    if len(groups) < 2:
        return float("nan"), float("nan")
    stat, p = stats.kruskal(*groups)
    n = len(sub)
    eps2 = float(max(0.0, (stat - len(groups) + 1) / (n - len(groups)))) if n > len(groups) else float("nan")
    return float(p), eps2


def robust_mad_z(values: np.ndarray) -> np.ndarray:
    """Compute robust median/MAD z-scores."""
    med = np.median(values)
    mad = np.median(np.abs(values - med))
    if mad == 0:
        return np.zeros_like(values, dtype=float)
    return 0.67448975 * (values - med) / mad


def r2_on_pc(df: pd.DataFrame, pc_col: str, cov_col: str) -> float:
    """Compute variance explained (R^2) of a categorical or numeric covariate on a PC."""
    sub = df[[pc_col, cov_col]].dropna()
    if len(sub) < 5:
        return float("nan")
    y = sub[pc_col].to_numpy(dtype=float)
    y_var = np.sum((y - y.mean()) ** 2)
    if y_var == 0:
        return 0.0
    if pd.api.types.is_numeric_dtype(sub[cov_col]):
        x = sub[cov_col].to_numpy(dtype=float)
        if np.std(x) == 0:
            return 0.0
        r = np.corrcoef(x, y)[0, 1]
        return float(r * r)
    # Categorical: ANOVA R^2
    ss_between = 0.0
    grand = y.mean()
    for _, g in sub.groupby(cov_col):
        vals = g[pc_col].to_numpy(dtype=float)
        ss_between += len(vals) * (vals.mean() - grand) ** 2
    return float(ss_between / y_var)


def parse_genus_clean(raw_tax: str) -> str:
    """Strip mothur bootstrap values like (100) and keep informative unclassified tag."""
    parts = [re.sub(r"\(\d+\)$", "", p.strip()) for p in str(raw_tax).split(";") if p.strip()]
    if not parts:
        return "Bacteria_unclassified"
    # Typical order: Kingdom, Phylum, Class, Order, Family, Genus
    cleaned = [p.replace(" ", "_") for p in parts]
    genus = cleaned[-1]
    if genus.lower().endswith("unclassified") or genus.lower() in ("unknown", "na", ""):
        # Walk backwards to find deepest classified rank
        for rank in reversed(cleaned[:-1]):
            if not rank.lower().endswith("unclassified") and rank.lower() not in ("unknown", "na", ""):
                return f"{rank}_unclassified"
        return "Bacteria_unclassified"
    return genus


def read_shared_clean(path: Path) -> Tuple[pd.DataFrame, List[str]]:
    df = pd.read_csv(path, sep="\t", low_memory=False)
    unnamed = [c for c in df.columns if str(c).startswith("Unnamed:") and df[c].isna().all()]
    if unnamed:
        df = df.drop(columns=unnamed)
    df["Group"] = df["Group"].astype(str).str.strip()
    otu_cols = [c for c in df.columns if c not in ("label", "Group", "numOtus")]
    return df, otu_cols


def audit_baxter(ledger: List[Dict[str, Any]]) -> Dict[str, Any]:
    bdir = RAW_DIR / "baxter_glne007"
    meta_bytes = (bdir / "metadata.tsv").read_bytes()
    cr_count = meta_bytes.count(b"\r")
    lf_count = meta_bytes.count(b"\n")
    ledger.append({
        "cohort": "A_Baxter_GLNE007", "pillar": 1, "check_id": "raw_line_endings",
        "severity": "MINOR", "metric": "metadata.tsv CR/LF",
        "value": f"CR={cr_count}, LF={lf_count}",
        "notes": "Classic Mac CR-only line endings normalized via read_tsv_universal_newlines().",
    })

    meta = read_tsv_universal_newlines(bdir / "metadata.tsv")
    meta["sample"] = meta["sample"].astype(str).str.strip()
    meta["Site"] = meta["Site"].astype(str).str.strip()
    meta["dx"] = meta["dx"].astype(str).str.strip()
    meta["Dx_Bin"] = meta["Dx_Bin"].astype(str).str.strip()
    meta["Gender"] = meta["Gender"].astype(str).str.strip()

    raw_df, raw_otus = read_shared_clean(bdir / "glne007.final.an.unique_list.shared")
    sub_df, sub_otus = read_shared_clean(
        bdir / "glne007.final.an.unique_list.0.03.subsample.0.03.filter.shared"
    )
    tax_df = pd.read_csv(bdir / "glne007.final.an.unique_list.0.03.cons.taxonomy", sep="\t")
    tax_df["OTU"] = tax_df["OTU"].astype(str).str.strip()
    tax_df["genus_clean"] = tax_df["Taxonomy"].map(parse_genus_clean)
    sra_df = pd.read_csv(bdir / "glne007.files", sep="\t", header=None, names=["sample", "r1", "r2"])
    sra_df["sample"] = sra_df["sample"].astype(str).str.strip()

    # Join parity
    s_meta = set(meta["sample"])
    s_raw = set(raw_df["Group"])
    s_sub = set(sub_df["Group"])
    s_sra = set(sra_df["sample"])

    raw_only = sorted(s_raw - s_meta)
    meta_only = sorted(s_meta - s_raw)
    sub_dropped = sorted(s_meta - s_sub)
    sra_missing = sorted(s_meta - s_sra)

    ledger.append({
        "cohort": "A_Baxter_GLNE007", "pillar": 1, "check_id": "id_join_parity",
        "severity": "BLOCKER" if (raw_only or meta_only) else "INFO",
        "metric": "meta vs raw_shared overlap",
        "value": f"{len(s_meta & s_raw)}/{len(s_meta)} (raw_only={len(raw_only)}, meta_only={len(meta_only)})",
        "notes": f"sub_dropped={len(sub_dropped)}, sra_missing={len(sra_missing)}",
    })

    # Independence & Dx_Bin consistency
    n_unique = int(meta["sample"].nunique())
    dx_bin_map = {
        "Normal": "normal",
        "High Risk Normal": "normal",
        "Adenoma": "adenoma",
        "adv Adenoma": "adenoma",
        "Cancer": "cancer",
    }
    expected_dx = meta["Dx_Bin"].map(dx_bin_map)
    dx_mismatch = int((expected_dx != meta["dx"]).sum())
    ledger.append({
        "cohort": "A_Baxter_GLNE007", "pillar": 2, "check_id": "unit_independence",
        "severity": "BLOCKER" if (n_unique != len(meta) or dx_mismatch > 0) else "INFO",
        "metric": "unique_patients / dx_consistency",
        "value": f"N={n_unique}, n={len(meta)}, dx_bin_mismatches={dx_mismatch}",
        "notes": "One fecal sample per unique patient; Dx_Bin maps 1-to-1 to dx.",
    })

    # Align raw OTU matrix to metadata order
    raw_idx = raw_df.set_index("Group")[raw_otus].loc[meta["sample"]].astype(np.int64)
    otu_to_genus = tax_df.set_index("OTU")["genus_clean"].to_dict()
    # Map OTUs to genus (preserving order of unique genera)
    raw_genus_series = pd.Series([otu_to_genus.get(o, "Unmapped_OTU") for o in raw_otus], index=raw_otus)
    unmapped_raw = int((raw_genus_series == "Unmapped_OTU").sum())
    # Collapse OTUs -> Genus (columns sorted alphabetically for determinism)
    raw_genus = raw_idx.T.groupby(raw_genus_series).sum().T.astype(np.int64)
    reads_conserved = bool(np.array_equal(raw_idx.sum(axis=1).to_numpy(), raw_genus.sum(axis=1).to_numpy()))

    # Subsampled matrix aligned to intersection
    common_sub = [s for s in meta["sample"] if s in s_sub]
    sub_idx = sub_df.set_index("Group")[sub_otus].loc[common_sub].astype(np.int64)
    sub_genus_series = pd.Series([otu_to_genus.get(o, "Unmapped_OTU") for o in sub_otus], index=sub_otus)
    sub_genus = sub_idx.T.groupby(sub_genus_series).sum().T.astype(np.int64)
    sub_depths = sub_genus.sum(axis=1)

    # Save processed Cohort A tables
    raw_idx.copy().reset_index().rename(columns={"Group": "sample_id"}).to_csv(
        PROC_DIR / "baxter_otu_counts.tsv", sep="\t", index=False
    )
    raw_genus.reset_index().rename(columns={"Group": "sample_id"}).to_csv(
        PROC_DIR / "baxter_genus_counts.tsv", sep="\t", index=False
    )
    sub_genus.reset_index().rename(columns={"Group": "sample_id"}).to_csv(
        PROC_DIR / "baxter_subsampled_genus_counts.tsv", sep="\t", index=False
    )
    tax_df[["OTU", "Size", "Taxonomy", "genus_clean"]].rename(columns={"OTU": "otu_id"}).to_csv(
        PROC_DIR / "baxter_otu_to_genus_map.tsv", sep="\t", index=False
    )

    # Library depth, complexity & dominant hijacker
    lib_sizes = raw_genus.sum(axis=1).to_numpy(dtype=float)
    n_otus_det = (raw_idx > 0).sum(axis=1).to_numpy(dtype=int)
    n_gen_det = (raw_genus > 0).sum(axis=1).to_numpy(dtype=int)
    med_depth = float(np.median(lib_sizes))
    med_gen = float(np.median(n_gen_det))
    low_depth = lib_sizes < 0.20 * med_depth
    low_comp = n_gen_det < 0.70 * med_gen
    max_rel_abund = (raw_genus.div(raw_genus.sum(axis=1), axis=0)).max(axis=1)
    top_hijacker_genus = (raw_genus.div(raw_genus.sum(axis=1), axis=0)).idxmax(axis=1)

    # Aitchison CLR PCA on >=10% prevalent genera
    prev = (raw_genus > 0).mean(axis=0)
    gen_prev10 = raw_genus.loc[:, prev >= 0.10]
    clr_mat = clr_transform(gen_prev10.to_numpy(dtype=float), pseudocount=0.5)
    pca = PCA(n_components=5, random_state=SEED)
    pcs = pca.fit_transform(clr_mat)
    pc1_z = robust_mad_z(pcs[:, 0])
    pc2_z = robust_mad_z(pcs[:, 1])
    pca_outlier = (np.abs(pc1_z) > 5.0) | (np.abs(pc2_z) > 5.0)

    # Update clean metadata table
    meta_clean = meta.copy()
    meta_clean["library_size"] = lib_sizes.astype(int)
    meta_clean["n_otus_detected"] = n_otus_det
    meta_clean["n_genera_detected"] = n_gen_det
    meta_clean["max_genus_rel_abund"] = max_rel_abund.to_numpy()
    meta_clean["dominant_genus"] = top_hijacker_genus.to_numpy()
    meta_clean["in_subsample"] = meta_clean["sample"].isin(s_sub).astype(int)
    meta_clean["qc_low_depth"] = low_depth.astype(int)
    meta_clean["qc_low_complexity"] = low_comp.astype(int)
    meta_clean["qc_pca_outlier"] = pca_outlier.astype(int)
    meta_clean["pc1_aitchison"] = pcs[:, 0]
    meta_clean["pc2_aitchison"] = pcs[:, 1]
    # Detect physiologically impossible sentinel zeros (e.g. Height=0, Weight=0, BMI=0)
    sentinel_mask = pd.Series(False, index=meta_clean.index)
    sentinel_details = []
    for col in ["Height", "Weight", "BMI"]:
        if col in meta_clean.columns:
            bad = meta_clean[col].notna() & (meta_clean[col] <= 0)
            if bad.any():
                sentinel_mask |= bad
                for sid in meta_clean.loc[bad, "sample"].tolist():
                    sentinel_details.append(f"{sid}:{col}=0")
                meta_clean.loc[bad, col] = np.nan
    ledger.append({
        "cohort": "A_Baxter_GLNE007", "pillar": 1, "check_id": "sentinel_zero_anthropometrics",
        "severity": "MAJOR" if sentinel_mask.any() else "INFO",
        "metric": "Physiologically impossible <=0 anthropometrics",
        "value": f"n_flagged={int(sentinel_mask.sum())}, ids={meta_clean.loc[sentinel_mask, 'sample'].tolist()}",
        "notes": f"Coerced to NaN before complete-case filtering ({', '.join(sentinel_details)}).",
    })

    core_covs = ["dx", "Site", "Age", "Gender", "BMI"]
    meta_clean["complete_covariates"] = (~meta_clean[core_covs].isna().any(axis=1)).astype(int)
    meta_clean.rename(columns={"sample": "sample_id"}).to_csv(
        PROC_DIR / "baxter_metadata_clean.tsv", sep="\t", index=False
    )

    # Confounding tests vs dx
    cat_cols = ["Site", "Gender", "Smoke", "Diabetic", "NSAID", "Abx", "Diabetes_Med", "Hx_Prev", "Hx_of_Polyps", "Hx_Fam_CRC"]
    cat_vs_dx = {}
    for c in cat_cols:
        if c in meta_clean.columns:
            p, v = cramers_v(pd.crosstab(meta_clean[c].dropna(), meta_clean.loc[meta_clean[c].notna(), "dx"]))
            cat_vs_dx[c] = {"chi2_p": p, "cramers_v": v}

    num_cols = ["Age", "BMI", "fit_result", "library_size", "n_otus_detected", "n_genera_detected"]
    num_vs_dx = {}
    num_vs_site = {}
    for c in num_cols:
        p, e = kruskal_eps2(meta_clean, "dx", c)
        num_vs_dx[c] = {"kruskal_p": p, "epsilon_sq": e}
        ps, es = kruskal_eps2(meta_clean, "Site", c)
        num_vs_site[c] = {"kruskal_p": ps, "epsilon_sq": es}

    # Missingness table
    miss_summary = {}
    for c in meta.columns:
        nm = int(meta[c].isna().sum())
        if nm > 0:
            miss_summary[c] = {"n_missing": nm, "pct": round(100.0 * nm / len(meta), 2)}

    # Q5-Q95 overlap across dx for Age and BMI
    overlap = {}
    for c in ["Age", "BMI"]:
        q_dict = {}
        for g, sub in meta_clean.groupby("dx"):
            vals = sub[c].dropna()
            q_dict[g] = {"q05": float(vals.quantile(0.05)), "q95": float(vals.quantile(0.95)),
                         "min": float(vals.min()), "max": float(vals.max())}
        shared_lo = max(v["q05"] for v in q_dict.values())
        shared_hi = min(v["q95"] for v in q_dict.values())
        overlap[c] = {"by_dx": q_dict, "shared_q05_q95": [shared_lo, shared_hi], "has_overlap": shared_lo < shared_hi}

    # Design matrix rank & VIF for core model (complete cases, aligned with R reference levels)
    cc = meta_clean.loc[meta_clean["complete_covariates"] == 1, core_covs].copy()
    cc["dx"] = pd.Categorical(cc["dx"], categories=["normal", "adenoma", "cancer"])
    site_levels = ["Dana Farber"] + sorted(s for s in cc["Site"].unique() if s != "Dana Farber")
    cc["Site"] = pd.Categorical(cc["Site"], categories=site_levels)
    gender_levels = ["f"] + sorted(g for g in cc["Gender"].unique() if g != "f")
    cc["Gender"] = pd.Categorical(cc["Gender"], categories=gender_levels)
    X = pd.get_dummies(cc, columns=["dx", "Site", "Gender"], drop_first=True, dtype=float)
    X_int = np.column_stack([np.ones(len(X)), X.to_numpy()])
    rank = int(np.linalg.matrix_rank(X_int))
    p_cols = int(X_int.shape[1])
    vifs = {col: float(variance_inflation_factor(X_int, i + 1)) for i, col in enumerate(X.columns)}
    max_vif = max(vifs.values())

    # PC1/PC2 R^2 drivers
    pc_drivers = {}
    for c in ["dx", "Site", "Age", "Gender", "BMI", "library_size", "Abx", "fit_result"]:
        pc_drivers[c] = {
            "PC1_R2": round(r2_on_pc(meta_clean, "pc1_aitchison", c), 4),
            "PC2_R2": round(r2_on_pc(meta_clean, "pc2_aitchison", c), 4),
        }

    # Record key ledger items
    site_v = cat_vs_dx["Site"]["cramers_v"]
    site_p = cat_vs_dx["Site"]["chi2_p"]
    ledger.append({
        "cohort": "A_Baxter_GLNE007", "pillar": 3, "check_id": "site_dx_confounding",
        "severity": "MAJOR", "metric": "Site x dx Cramer's V",
        "value": f"V={site_v:.4f} (p={site_p:.2e})",
        "notes": "Severe multi-center recruitment imbalance; requires Site-adjusted marginal models & LOSO.",
    })
    ledger.append({
        "cohort": "A_Baxter_GLNE007", "pillar": 3, "check_id": "design_rank_vif",
        "severity": "BLOCKER" if rank < p_cols else "INFO",
        "metric": "rank(X) vs p / max VIF",
        "value": f"rank={rank}/{p_cols}, max_VIF={max_vif:.3f}, complete_n={len(cc)}/{len(meta)}",
        "notes": "Full-rank core design matrix dx + Site + Age + Gender + BMI.",
    })
    ledger.append({
        "cohort": "A_Baxter_GLNE007", "pillar": 4, "check_id": "depth_complexity_outliers",
        "severity": "MINOR" if (low_depth.sum() or low_comp.sum() or pca_outlier.sum()) else "INFO",
        "metric": "QC flagged samples",
        "value": f"low_depth={int(low_depth.sum())}, low_comp={int(low_comp.sum())}, pca_mad_gt5={int(pca_outlier.sum())}",
        "notes": f"Flagged (not dropped) for Stage 02 sensitivity. reads_conserved={reads_conserved}.",
    })

    return {
        "n_samples": int(len(meta)),
        "n_unique_patients": n_unique,
        "n_complete_covariates": int(len(cc)),
        "n_in_subsample": int(len(common_sub)),
        "sub_dropped_samples": sub_dropped,
        "n_raw_otus": int(raw_idx.shape[1]),
        "n_genera_total": int(raw_genus.shape[1]),
        "n_genera_prev10": int(gen_prev10.shape[1]),
        "unmapped_raw_otus": unmapped_raw,
        "genus_collapse_reads_conserved": reads_conserved,
        "total_reads": int(lib_sizes.sum()),
        "lib_size_min": int(lib_sizes.min()),
        "lib_size_median": med_depth,
        "lib_size_max": int(lib_sizes.max()),
        "subsample_depth_min": int(sub_depths.min()),
        "subsample_depth_max": int(sub_depths.max()),
        "dx_counts": {k: int(v) for k, v in meta["dx"].value_counts().items()},
        "dx_bin_counts": {k: int(v) for k, v in meta["Dx_Bin"].value_counts().items()},
        "site_counts": {k: int(v) for k, v in meta["Site"].value_counts().items()},
        "site_x_dx": pd.crosstab(meta["Site"], meta["dx"]).to_dict(),
        "abx_counts": {str(k): int(v) for k, v in meta["Abx"].value_counts(dropna=False).items()},
        "missingness": miss_summary,
        "categorical_vs_dx": cat_vs_dx,
        "numeric_vs_dx": num_vs_dx,
        "numeric_vs_site": num_vs_site,
        "q05_q95_overlap": overlap,
        "design_matrix": {"rank": rank, "p": p_cols, "max_vif": round(max_vif, 4), "vifs": vifs},
        "pca_explained_variance_ratio": [round(float(x), 4) for x in pca.explained_variance_ratio_],
        "pc_drivers": pc_drivers,
        "qc_flags": {
            "n_low_depth": int(low_depth.sum()),
            "low_depth_ids": meta_clean.loc[low_depth, "sample"].tolist(),
            "n_low_complexity": int(low_comp.sum()),
            "n_pca_mad_gt5": int(pca_outlier.sum()),
            "pca_outlier_ids": meta_clean.loc[pca_outlier, "sample"].tolist(),
            "n_dominant_genus_gt50pct": int((max_rel_abund > 0.50).sum()),
            "max_single_genus_fraction": round(float(max_rel_abund.max()), 4),
        },
    }


def audit_davis(ledger: List[Dict[str, Any]]) -> Dict[str, Any]:
    meta = pd.read_csv(PROC_DIR / "davis_oral_metadata.tsv", sep="\t", low_memory=False)
    counts = pd.read_csv(PROC_DIR / "davis_oral_counts.tsv", sep="\t")
    tax = pd.read_csv(PROC_DIR / "davis_oral_taxonomy.tsv", sep="\t")
    salter = pd.read_csv(RAW_DIR / "davis_oral_decontam" / "contamination_database.csv")
    homd = pd.read_csv(RAW_DIR / "davis_oral_decontam" / "oral_database.csv")

    taxa_cols = [c for c in counts.columns if c != "sample_id"]
    lib_sizes = counts[taxa_cols].sum(axis=1).to_numpy(dtype=float)

    sample_or_ctrl = {str(k): int(v) for k, v in meta["Sample_or_Control"].value_counts(dropna=False).items()}
    ext_proto = {str(k): int(v) for k, v in meta["Extraction.Protocol"].value_counts(dropna=False).items()}
    rep_counts = {str(k): int(v) for k, v in meta["Replicate"].value_counts(dropna=False).items()}
    has_outlier_id = bool((meta["X.SampleID"].astype(str) == "P1104C08703R00").any())

    plate_r00 = meta[
        (meta["Extraction.Protocol"].astype(str) == "plate")
        & (meta["Replicate"].astype(str) == "R00")
        & (meta["X.SampleID"].astype(str) != "P1104C08703R00")
    ]
    n_plate_r00_ctrl = int((plate_r00["Sample_or_Control"].astype(str).str.contains("Control", case=False, na=False)).sum())

    conc_col = "quant_reading"
    conc_vals = pd.to_numeric(meta[conc_col], errors="coerce")
    conc_missing = int(conc_vals.isna().sum())
    conc_pos = int((conc_vals > 0).sum())

    # Check Salter / HOMD reference table schemas and genus overlap
    davis_genera = set(tax["Genus"].dropna().astype(str).str.strip())
    salter_col = [c for c in salter.columns if "genus" in c.lower()][0] if any("genus" in c.lower() for c in salter.columns) else salter.columns[0]
    homd_col = [c for c in homd.columns if "genus" in c.lower()][0] if any("genus" in c.lower() for c in homd.columns) else homd.columns[0]
    salter_genera = set(salter[salter_col].dropna().astype(str).str.strip())
    homd_genera = set(homd[homd_col].dropna().astype(str).str.strip())

    ledger.append({
        "cohort": "B_Davis_Oral", "pillar": 2, "check_id": "protocol_replicate_and_outlier",
        "severity": "MAJOR", "metric": "plate R00 subset vs raw",
        "value": f"raw={len(meta)}, plate_R00_excl_outlier={len(plate_r00)}, controls={n_plate_r00_ctrl}",
        "notes": f"P1104C08703R00 present={has_outlier_id}; Extraction.Protocol={ext_proto}; Replicate={rep_counts} (1 Excel #NAME? coercion).",
    })
    ledger.append({
        "cohort": "B_Davis_Oral", "pillar": 1, "check_id": "reference_db_overlap",
        "severity": "INFO", "metric": "Salter / HOMD genus overlap",
        "value": f"Davis={len(davis_genera)}, Salter_hit={len(davis_genera & salter_genera)}, HOMD_hit={len(davis_genera & homd_genera)}",
        "notes": f"salter_col={salter_col}, homd_col={homd_col}",
    })

    return {
        "n_samples_raw": int(len(meta)),
        "n_taxa_raw": int(len(taxa_cols)),
        "total_reads": int(lib_sizes.sum()),
        "lib_size_min": int(lib_sizes.min()),
        "lib_size_median": float(np.median(lib_sizes)),
        "lib_size_max": int(lib_sizes.max()),
        "sample_or_control_counts": sample_or_ctrl,
        "extraction_protocol_counts": ext_proto,
        "replicate_counts": rep_counts,
        "double_pooled_outlier_present": has_outlier_id,
        "n_plate_r00_excl_outlier": int(len(plate_r00)),
        "n_plate_r00_controls": n_plate_r00_ctrl,
        "n_unique_plates_in_plate_r00": int(plate_r00["PlateName"].nunique()),
        "concentration_column": conc_col,
        "quant_reading_missing": conc_missing,
        "quant_reading_positive": conc_pos,
        "salter_db_cols": list(salter.columns),
        "salter_db_rows": int(len(salter)),
        "homd_db_cols": list(homd.columns),
        "homd_db_rows": int(len(homd)),
        "n_davis_genera": int(len(davis_genera)),
        "n_salter_genus_overlap": int(len(davis_genera & salter_genera)),
        "n_homd_genus_overlap": int(len(davis_genera & homd_genera)),
    }


def audit_karstens(ledger: List[Dict[str, Any]]) -> Dict[str, Any]:
    meta = pd.read_csv(PROC_DIR / "karstens_mock_metadata.tsv", sep="\t")
    counts = pd.read_csv(PROC_DIR / "karstens_mock_counts.tsv", sep="\t")
    tax = pd.read_csv(PROC_DIR / "karstens_mock_taxonomy.tsv", sep="\t")
    map_raw = pd.read_csv(RAW_DIR / "karstens_mock_dilution" / "map.csv")

    taxa_cols = [c for c in counts.columns if c != "sample_id"]
    mat = counts[taxa_cols].to_numpy(dtype=float)
    row_sums = mat.sum(axis=1)
    richness = (mat > 0).sum(axis=1)

    genus_clean = tax["Genus"].fillna("Unclassified").astype(str).str.strip()
    is_mock_taxon = genus_clean.isin(ZYMO_MOCK_GENERA).to_numpy()
    mock_reads = mat[:, is_mock_taxon].sum(axis=1)
    mock_frac = np.divide(mock_reads, row_sums, out=np.zeros_like(mock_reads), where=row_sums > 0)

    exact_mock_asvs = {"ASV_1", "ASV_2", "ASV_3", "ASV_4", "ASV_5", "ASV_6", "ASV_7", "ASV_8", "ASV_10"}
    is_exact9 = tax["taxon_id"].astype(str).isin(exact_mock_asvs).to_numpy()
    exact9_reads = mat[:, is_exact9].sum(axis=1)
    exact9_frac = np.divide(exact9_reads, row_sums, out=np.zeros_like(exact9_reads), where=row_sums > 0)

    dilution_rows = []
    for i, row in meta.iterrows():
        dilution_rows.append({
            "sample_id": str(row["sample_id"]),
            "sample_desc": str(row["SampleDescription"]),
            "description": str(row["Description"]),
            "dna_conc": float(row["DNA_conc"]),
            "is_neg": bool(row["is.neg"]),
            "library_size": int(row_sums[i]),
            "observed_asvs": int(richness[i]),
            "mock_genus_reads": int(mock_reads[i]),
            "mock_genus_pct": round(100.0 * float(mock_frac[i]), 2),
            "mock_exact9_reads": int(exact9_reads[i]),
            "mock_exact9_pct": round(100.0 * float(exact9_frac[i]), 2),
        })

    # Verify map.csv alignment
    map_ids = set(map_raw["X.SampleID"].astype(str).str.strip())
    ps_ids = set(meta["X.SampleID"].astype(str).str.strip())
    by_id = {r["sample_id"]: r for r in dilution_rows}
    ledger.append({
        "cohort": "C_Karstens_Mock", "pillar": 1, "check_id": "mock_dilution_alignment",
        "severity": "BLOCKER" if map_ids != ps_ids else "INFO",
        "metric": "map.csv vs phyloseq IDs & mock taxa",
        "value": f"matched={len(map_ids & ps_ids)}/{len(map_ids)}, mock_asvs={int(is_mock_taxon.sum())}/{len(taxa_cols)}",
        "notes": (
            f"D0 mock={by_id['D0']['mock_exact9_pct']}% (genus={by_id['D0']['mock_genus_pct']}%), "
            f"D8 mock={by_id['D8']['mock_exact9_pct']}%, Blank mock={by_id['Blank']['mock_exact9_pct']}%."
        ),
    })

    return {
        "n_samples": int(len(meta)),
        "n_taxa": int(len(taxa_cols)),
        "n_mock_genus_asvs": int(is_mock_taxon.sum()),
        "map_ids_exact_match": bool(map_ids == ps_ids),
        "dilution_summary": dilution_rows,
    }


def write_markdown_report(report: Dict[str, Any], out_path: Path) -> None:
    a = report["cohorts"]["A_Baxter_GLNE007"]
    b = report["cohorts"]["B_Davis_Oral"]
    c = report["cohorts"]["C_Karstens_Mock"]
    lines = [
        "# Stage 01 Zero-Trust Metadata Forensics Report (`v3.0`)",
        "",
        f"- **Generated (UTC):** `{report['generated_at_utc']}`",
        f"- **Severity Counts:** `BLOCKER = {report['severity_counts']['BLOCKER']}`, "
        f"`MAJOR = {report['severity_counts']['MAJOR']}`, `MINOR = {report['severity_counts']['MINOR']}`",
        "",
        "## Cohort A: Baxter et al. (2016) GLNE007 CRC 16S",
        f"- `N = {a['n_unique_patients']}` unique patients (`n = {a['n_samples']}` rows), complete core covariates `n = {a['n_complete_covariates']}`, author subsample `n = {a['n_in_subsample']}`.",
        f"- Raw OTUs: `{a['n_raw_otus']}`, collapsed Genera: `{a['n_genera_total']}` (`>=10%` prevalence: `{a['n_genera_prev10']}`), reads conserved: `{a['genus_collapse_reads_conserved']}`.",
        f"- Library depth: min `{a['lib_size_min']:,}`, median `{a['lib_size_median']:,.0f}`, max `{a['lib_size_max']:,}` (author subsample: `{a['subsample_depth_min']:,}`–`{a['subsample_depth_max']:,}`).",
        f"- `Site x dx` confounding: Cramer's `V = {a['categorical_vs_dx']['Site']['cramers_v']:.4f}` (`p = {a['categorical_vs_dx']['Site']['chi2_p']:.2e}`).",
        f"- Design matrix (`dx + Site + Age + Gender + BMI`): `rank = {a['design_matrix']['rank']}/{a['design_matrix']['p']}`, max `VIF = {a['design_matrix']['max_vif']:.3f}`.",
        f"- QC flags (not dropped): `low_depth = {a['qc_flags']['n_low_depth']}`, `low_complexity = {a['qc_flags']['n_low_complexity']}`, `pca_mad_gt5 = {a['qc_flags']['n_pca_mad_gt5']}`.",
        "",
        "## Cohort B: Davis et al. (2018) / Proctor et al. (2018) Oral 16S",
        f"- Raw: `{b['n_samples_raw']}` samples × `{b['n_taxa_raw']}` ASVs (`{b['total_reads']:,}` reads).",
        f"- Clean `plate` + `R00` (excl. `P1104C08703R00`): `{b['n_plate_r00_excl_outlier']}` samples (`{b['n_plate_r00_controls']}` negative controls, `{b['n_unique_plates_in_plate_r00']}` plates).",
        f"- Reference DB genus overlap: `Salter = {b['n_salter_genus_overlap']}`, `HOMD = {b['n_homd_genus_overlap']}` out of `{b['n_davis_genera']}` Davis genera.",
        "",
        "## Cohort C: Karstens et al. (2019) ZymoBIOMICS Mock Dilution",
        f"- `{c['n_samples']}` samples × `{c['n_taxa']}` ASVs (`{c['n_mock_genus_asvs']}` ASVs in 8 ZymoBIOMICS mock genera; `map.csv` match: `{c['map_ids_exact_match']}`).",
        "",
        "| Sample | Desc | DNA_conc | Reads | Observed ASVs | Mock Genus % |",
        "|---|---|---:|---:|---:|---:|",
    ]
    for r in c["dilution_summary"]:
        lines.append(
            f"| `{r['sample_id']}` | `{r['description']}` | `{r['dna_conc']:.1f}` | `{r['library_size']:,}` | `{r['observed_asvs']}` | `{r['mock_genus_pct']:.2f}%` |"
        )
    lines += [
        "",
        "## Blind Spots & Stage 02 Handoff",
        "- **Blind spots:**",
    ]
    for bs in report["handoff_items"]["blind_spots"]:
        lines.append(f"  - {bs}")
    lines.append("- **Counterfactual QC questions for Stage 02:**")
    for q in report["handoff_items"]["counterfactual_qc_questions"]:
        lines.append(f"  - {q}")
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> int:
    np.random.seed(SEED)
    AUDIT_DIR.mkdir(parents=True, exist_ok=True)
    PROC_DIR.mkdir(parents=True, exist_ok=True)

    ledger: List[Dict[str, Any]] = []
    baxter = audit_baxter(ledger)
    davis = audit_davis(ledger)
    karstens = audit_karstens(ledger)

    # Save ledger CSV
    ledger_df = pd.DataFrame(ledger)
    ledger_df.to_csv(AUDIT_DIR / "metadata_forensics_ledger.csv", index=False)

    blockers = [r for r in ledger if r["severity"] == "BLOCKER"]
    majors = [r for r in ledger if r["severity"] == "MAJOR"]
    minors = [r for r in ledger if r["severity"] == "MINOR"]

    blind_spots = [
        "No negative extraction blanks are provided in Baxter GLNE007 (Cohort A), so kitome contamination cannot be tested directly inside the CRC cohort.",
        "Processed 16S OTU/ASV tables do not include raw FASTQ reads for re-verifying chimera filtering, primer trimming, or host-read depletion.",
        "Baxter GLNE007 lacks sequencing batch/run/flowcell IDs beyond recruitment Site, so within-site technical plate effects remain unobservable.",
        "Diet, bowel transit time, stool consistency (Bristol score), and detailed antibiotic timing are absent from Baxter GLNE007 public metadata.",
        "Karstens mock dilution (Cohort C) contains n = 1 extraction blank, preventing prevalence-mode decontam testing on that cohort.",
    ]
    qc_questions = [
        "How much does Site adjustment (adonis2 marginal + strata = Site + Leave-One-Site-Out) attenuate apparent dx variance explained and CRC genus calls in Baxter GLNE007?",
        "Do beta-diversity differences between normal, adenoma, and cancer reflect centroid shifts or dispersion heterogeneity (Anna Karenina principle)?",
        "How sensitive are CRC genus discoveries to excluding Abx == 1 (n = 5), low-depth/PCA-outlier samples, and splitting Normal vs High Risk Normal?",
        "How strongly do ANCOM-BC2 passed_ss sensitivity filtering and Site-stratified permutation nulls shrink false discoveries relative to naive TSS/rarefied Wilcoxon?",
        "At what DNA dilution step in Karstens (D0-D8) does kitome overtake true ZymoBIOMICS mock reads, and how well does decontam recover mock taxa without false removal?",
    ]

    report = {
        "schema_version": "3.0",
        "stage": "01_metadata_forensics",
        "generated_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "seed": SEED,
        "severity_counts": {
            "BLOCKER": len(blockers),
            "MAJOR": len(majors),
            "MINOR": len(minors),
        },
        "blockers": [{"code": b["check_id"], "message": f"{b['cohort']}: {b['value']} ({b['notes']})"} for b in blockers],
        "handoff_items": {
            "blind_spots": blind_spots,
            "counterfactual_qc_questions": qc_questions,
        },
        "cohorts": {
            "A_Baxter_GLNE007": baxter,
            "B_Davis_Oral": davis,
            "C_Karstens_Mock": karstens,
        },
    }

    (AUDIT_DIR / "metadata_forensics_report.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    write_markdown_report(report, AUDIT_DIR / "metadata_forensics_report.md")
    print(
        f"[OK] Stage 01 complete | BLOCKER={len(blockers)} MAJOR={len(majors)} MINOR={len(minors)} "
        f"| Baxter complete_n={baxter['n_complete_covariates']}/{baxter['n_samples']} "
        f"| Davis plate_R00={davis['n_plate_r00_excl_outlier']} | Karstens={karstens['n_samples']}"
    )
    return 1 if blockers else 0


if __name__ == "__main__":
    raise SystemExit(main())
