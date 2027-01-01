"""Stage 6: Emit single-source key_metrics.json and build DocOnce Tactile Black results/report.html (v2.0.0)."""

from __future__ import annotations

import datetime as dt
import html
import json
from pathlib import Path
from typing import Any, Dict

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
AUDIT_DIR = REPO_ROOT / "results" / "audits"
TAB_DIR = REPO_ROOT / "results" / "tables"
OUT_METRICS = TAB_DIR / "key_metrics.json"
OUT_HTML = REPO_ROOT / "results" / "report.html"


def fmt_p(p: float) -> str:
    if pd.isna(p):
        return "NA"
    if p <= 0.0:
        return "&lt; 1.00e-04"
    if p < 1e-4:
        return f"{p:.2e}"
    return f"{p:.4f}"


def sanitize_json(obj: Any) -> Any:
    """Recursively replace float NaN/Inf with None so output is strict RFC 8259 JSON."""
    if isinstance(obj, float):
        return None if (pd.isna(obj) or obj in (float("inf"), float("-inf"))) else obj
    if isinstance(obj, dict):
        return {k: sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [sanitize_json(v) for v in obj]
    return obj


def build_key_metrics() -> Dict[str, Any]:
    preflight = json.loads((AUDIT_DIR / "stage0_5_preflight.json").read_text(encoding="utf-8"))
    meta_rep = json.loads((AUDIT_DIR / "metadata_forensics_report.json").read_text(encoding="utf-8"))
    hyp_rep = json.loads((AUDIT_DIR / "hypothesis_audit_report.json").read_text(encoding="utf-8"))
    beta_js = json.loads((TAB_DIR / "stage2_beta_summary.json").read_text(encoding="utf-8"))
    da_js = json.loads((TAB_DIR / "stage3_da_summary.json").read_text(encoding="utf-8"))
    dec_js = json.loads((TAB_DIR / "stage4_decontam_summary.json").read_text(encoding="utf-8"))
    p5_js = json.loads((TAB_DIR / "stage5_perturbation_summary.json").read_text(encoding="utf-8"))

    perm_df = pd.read_csv(TAB_DIR / "stage2_permanova_summary.csv")
    disp_df = pd.read_csv(TAB_DIR / "stage2_betadisper_summary.csv")
    ws_disp_df = pd.read_csv(TAB_DIR / "stage2_within_site_betadisper.csv")
    da_sum = pd.read_csv(TAB_DIR / "stage3_da_method_summary.csv")
    null_sum = pd.read_csv(TAB_DIR / "stage3_null_summary.csv")
    pc_df = pd.read_csv(TAB_DIR / "stage3_pseudocount_sensitivity.csv")
    oral_df = pd.read_csv(TAB_DIR / "stage4_oral_decontam_benchmark.csv")
    mock_m = pd.read_csv(TAB_DIR / "stage4_mock_decontam_metrics.csv")
    mock_curve = pd.read_csv(TAB_DIR / "stage4_mock_dilution_curve.csv")
    vdf = pd.read_csv(TAB_DIR / "stage5_perturbation_verdicts.csv")
    dxbin_df = pd.read_csv(TAB_DIR / "stage5_dxbin_categorical_vs_ordinal.csv")

    a = meta_rep["cohorts"]["A_Baxter_GLNE007"]
    b = meta_rep["cohorts"]["B_Davis_Oral"]
    c = meta_rep["cohorts"]["C_Karstens_Mock"]

    def get_perm(dist: str, model: str, term: str | None = None) -> Dict[str, Any]:
        sub = perm_df[(perm_df["distance"] == dist) & (perm_df["model"] == model)]
        if term is not None:
            sub = sub[sub["term"] == term]
        row = sub.iloc[0]
        return {"R2": round(float(row["R2"]), 4), "F": round(float(row["F_stat"]), 3), "p": float(row["p_value"])}

    def get_disp(dist: str) -> Dict[str, Any]:
        row = disp_df[disp_df["distance"] == dist].iloc[0]
        return {
            "dx_F": round(float(row["dx_F"]), 3),
            "dx_p": float(row["dx_p"]),
            "pw_adenoma_normal_p": float(row["pw_adenoma_normal_p"]),
            "pw_cancer_normal_p": float(row["pw_cancer_normal_p"]),
            "pw_cancer_adenoma_p": float(row["pw_cancer_adenoma_p"]),
            "site_F": round(float(row["site_F"]), 3),
            "site_p": float(row["site_p"]),
            "mean_normal": round(float(row["mean_dist_normal"]), 3),
            "mean_adenoma": round(float(row["mean_dist_adenoma"]), 3),
            "mean_cancer": round(float(row["mean_dist_cancer"]), 3),
        }

    ab_null = null_sum.loc[(null_sum["method"] == "ANCOMBC2_Adjusted") & (null_sum["null_scheme"] == "site_stratified")].iloc[0]
    al_null = null_sum.loc[(null_sum["method"] == "ALDEx2_GLM_Adjusted") & (null_sum["null_scheme"] == "site_stratified")].iloc[0]
    raref_c = null_sum.loc[(null_sum["method"] == "Rarefied_Wilcoxon") & (null_sum["null_scheme"] == "site_stratified")].iloc[0]
    raref_a = null_sum.loc[(null_sum["method"] == "Rarefied_Wilcoxon_Active87") & (null_sum["null_scheme"] == "site_stratified")].iloc[0]

    jmat = pd.read_csv(TAB_DIR / "stage3_da_jaccard_matrix.csv").set_index("method")
    j_cols = [col for col in ["TSS_Wilcoxon_Naive", "Rarefied_Wilcoxon", "Pure_Rarefied", "CLR_OLS_Adjusted", "LinDA_Adjusted", "ALDEx2_GLM_Adjusted", "ANCOMBC2_passed_ss"] if col in jmat.columns]
    j_sub = jmat.loc[j_cols, j_cols].to_numpy()
    j_off = j_sub[~pd.isna(j_sub) & (j_sub < 1.0)]

    km = {
        "schema_version": "3.0",
        "generated_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "project": "microbiome-compositional-forensics",
        "version": "2.0.0",
        "manifest_total_files": int(preflight["manifest_total_files"]),
        "manifest_total_bytes": int(preflight["manifest_total_bytes"]),
        "peak_rss_gib": float(preflight["peak_rss_gib"]),
        "python_version": str(preflight["python_version"]),
        "r_version": str(preflight["r_version"]),
        "stage1_severity_counts": meta_rep["severity_counts"],
        "cohort_a_baxter": {
            "n_samples": int(a["n_samples"]),
            "n_unique_patients": int(a["n_unique_patients"]),
            "n_complete_covariates": int(a["n_complete_covariates"]),
            "n_raw_otus": int(a["n_raw_otus"]),
            "n_genera_total": int(a["n_genera_total"]),
            "n_genera_prev10": int(a["n_genera_prev10"]),
            "n_nonzero_sub_taxa": int(da_js["n_nonzero_sub_taxa"]),
            "pure_rarefaction_depth": int(da_js["pure_rarefaction_depth"]),
            "total_reads": int(a["total_reads"]),
            "lib_size_min": int(a["lib_size_min"]),
            "lib_size_median": float(a["lib_size_median"]),
            "lib_size_max": int(a["lib_size_max"]),
            "subsample_depth_min": int(a["subsample_depth_min"]),
            "subsample_depth_max": int(a["subsample_depth_max"]),
            "lib_size_site_kruskal_p": float(a["numeric_vs_site"]["library_size"]["kruskal_p"]),
            "site_dx_cramers_v": round(float(a["categorical_vs_dx"]["Site"]["cramers_v"]), 4),
            "site_dx_p": float(a["categorical_vs_dx"]["Site"]["chi2_p"]),
            "age_dx_p": float(a["numeric_vs_dx"]["Age"]["kruskal_p"]),
            "gender_dx_v": round(float(a["categorical_vs_dx"]["Gender"]["cramers_v"]), 4),
            "gender_dx_p": float(a["categorical_vs_dx"]["Gender"]["chi2_p"]),
            "bmi_dx_p": float(a["numeric_vs_dx"]["BMI"]["kruskal_p"]),
            "design_rank": f"{a['design_matrix']['rank']}/{a['design_matrix']['p']}",
            "max_vif": float(a["design_matrix"]["max_vif"]),
            "n_low_complexity": int(a["qc_flags"]["n_low_complexity"]),
        },
        "cohort_b_davis_oral": {
            "benchmark_type": "reference_based_proxy_benchmark",
            "n_samples_raw": int(b["n_samples_raw"]),
            "n_taxa_raw": int(b["n_taxa_raw"]),
            "n_plate_r00_clean": int(b["n_plate_r00_excl_outlier"]),
            "n_true_samples": int(dec_js["cohort_b_oral"]["n_true_samples"]),
            "n_controls": int(b["n_plate_r00_controls"]),
            "n_plates": int(b["n_unique_plates_in_plate_r00"]),
            "n_salter_only_asvs": int(dec_js["cohort_b_oral"]["n_salter_only_asvs"]),
            "n_homd_only_asvs": int(dec_js["cohort_b_oral"]["n_homd_only_asvs"]),
            "n_both_asvs": int(dec_js["cohort_b_oral"]["n_both_asvs"]),
            "n_neither_asvs": int(dec_js["cohort_b_oral"]["n_neither_asvs"]),
            "pct_unclassifiable_asvs": float(dec_js["cohort_b_oral"]["pct_unclassifiable_asvs"]),
            "oral_benchmark": oral_df.to_dict(orient="records"),
        },
        "cohort_c_karstens_mock": {
            "n_samples": int(c["n_samples"]),
            "n_blanks": int(dec_js["cohort_c_mock"]["n_blanks"]),
            "prevalence_mode_available": bool(dec_js["cohort_c_mock"]["prevalence_mode_available"]),
            "n_taxa_raw": int(c["n_taxa"]),
            "n_taxa_evaluated": int(dec_js["cohort_c_mock"]["n_taxa_in_dilutions"]),
            "n_exact_mock_asvs": int(dec_js["cohort_c_mock"]["n_exact_mock_asvs"]),
            "n_true_contam_asvs": int(dec_js["cohort_c_mock"]["n_true_contaminant_asvs"]),
            "dilution_curve": mock_curve.to_dict(orient="records"),
            "decontam_metrics": mock_m.to_dict(orient="records"),
        },
        "stage2_beta_diversity": {
            "primary_distance": str(beta_js["primary_distance"]),
            "permutations": int(beta_js["permutations"]),
            "aitchison_pca_var_pc1_pc2": beta_js["aitchison_pca_var_pc1_pc2"],
            "bray_curtis_raw_unadj_dx": get_perm("BrayCurtis_Genus_Raw", "unadjusted_dx"),
            "bray_curtis_raw_adj_dx": get_perm("BrayCurtis_Genus_Raw", "adjusted_margin", "dx"),
            "bray_curtis_raw_blocks_dx": get_perm("BrayCurtis_Genus_Raw", "adjusted_blocks_site", "dx"),
            "bray_curtis_raw_adj_site": get_perm("BrayCurtis_Genus_Raw", "adjusted_margin", "Site"),
            "bray_curtis_raw_betadisper": get_disp("BrayCurtis_Genus_Raw"),
            "aitchison_genus_unadj_dx": get_perm("Aitchison_Genus", "unadjusted_dx"),
            "aitchison_genus_adj_dx": get_perm("Aitchison_Genus", "adjusted_margin", "dx"),
            "aitchison_genus_blocks_dx": get_perm("Aitchison_Genus", "adjusted_blocks_site", "dx"),
            "aitchison_genus_adj_site": get_perm("Aitchison_Genus", "adjusted_margin", "Site"),
            "aitchison_genus_betadisper": get_disp("Aitchison_Genus"),
            "jaccard_genus_blocks_dx": get_perm("Jaccard_Genus_Raw", "adjusted_blocks_site", "dx"),
            "jaccard_genus_betadisper": get_disp("Jaccard_Genus_Raw"),
            "aitchison_otu_blocks_dx": get_perm("Aitchison_OTU_Sensitivity", "adjusted_blocks_site", "dx"),
            "aitchison_otu_betadisper": get_disp("Aitchison_OTU_Sensitivity"),
            "within_site_betadisper_n_rows": int(len(ws_disp_df)),
        },
        "stage3_da_and_nulls": {
            "observed_null_param_parity": bool(da_js["observed_null_param_parity"]),
            "B_fast_null": int(da_js["B_fast_null"]),
            "B_heavy_null": int(da_js["B_heavy_null"]),
            "aldex2_mc_samples": int(da_js["aldex2_mc_samples_obs_and_null"]),
            "linda_mode_bias_cancer": float(da_js["linda_mode_bias_cancer"]),
            "jaccard_min": round(float(j_off.min()), 4) if len(j_off) else None,
            "jaccard_max": round(float(j_off.max()), 4) if len(j_off) else None,
            "ols_diagnostics_summary": da_js["ols_diagnostics_summary"],
            "pseudocount_sensitivity": pc_df.to_dict(orient="records"),
            "da_method_summary": da_sum.to_dict(orient="records"),
            "null_summary": null_sum.to_dict(orient="records"),
            "ancombc2_raw_null_median": float(ab_null["median_fdr05"]),
            "ancombc2_raw_null_mean": float(ab_null["mean_fdr05"]),
            "ancombc2_raw_null_fpr": float(ab_null["mean_fpr_p05"]),
            "ancombc2_passed_ss_null_median": float(ab_null["median_fdr05_passed_ss"]),
            "ancombc2_passed_ss_null_mean": float(ab_null["mean_fdr05_passed_ss"]),
            "ancombc2_passed_ss_null_max": int(ab_null["max_fdr05_passed_ss"]),
            "ancombc2_passed_ss_null_fwer": float(ab_null["fwer_passed_ss"]),
            "ancombc2_passed_ss_null_fwer_ci95": [float(ab_null["fwer_passed_ss_ci95_low"]), float(ab_null["fwer_passed_ss_ci95_high"])],
            "aldex2_null_fwer": float(al_null["fwer_fdr05"]),
            "aldex2_null_fwer_ci95": [float(al_null["fwer_ci95_low"]), float(al_null["fwer_ci95_high"])],
            "rarefied_common115_fpr": float(raref_c["mean_fpr_p05"]),
            "rarefied_active87_fpr": float(raref_a["mean_fpr_p05"]),
            "ancombc2_cancer_hits": da_js["ancombc2_cancer_hits"],
        },
        "stage5_perturbations": {
            "p3_hrnormal_vs_normal_fdr05": int(p5_js["p3_hrnormal_vs_normal"]["n_genera_fdr05"]),
            "p3_hrnormal_vs_normal_p05": int(p5_js["p3_hrnormal_vs_normal"]["n_genera_p05"]),
            "p4_nonlinearity_summary": p5_js["p4_nonlinearity_summary"],
            "dxbin_comparison_rows": int(len(dxbin_df)),
            "verdict_counts": hyp_rep["handoff_items"]["verdict_counts"],
            "headline_hypotheses": hyp_rep["headline_hypotheses"],
            "robust_genera": vdf.loc[vdf["verdict"] == "ROBUST", "taxon"].tolist(),
        },
        "blind_spots": meta_rep["handoff_items"]["blind_spots"],
        "untested_space": hyp_rep["handoff_items"]["untested_space"],
    }
    km_clean = sanitize_json(km)
    OUT_METRICS.write_text(json.dumps(km_clean, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"[OK] Wrote {OUT_METRICS}")
    return km_clean


def render_html(km: Dict[str, Any]) -> None:
    perm_df = pd.read_csv(TAB_DIR / "stage2_permanova_summary.csv")
    disp_df = pd.read_csv(TAB_DIR / "stage2_betadisper_summary.csv")
    ws_disp_df = pd.read_csv(TAB_DIR / "stage2_within_site_betadisper.csv")
    da_sum = pd.read_csv(TAB_DIR / "stage3_da_method_summary.csv")
    null_sum = pd.read_csv(TAB_DIR / "stage3_null_summary.csv")
    pc_df = pd.read_csv(TAB_DIR / "stage3_pseudocount_sensitivity.csv")
    oral_df = pd.read_csv(TAB_DIR / "stage4_oral_decontam_benchmark.csv")
    mock_m = pd.read_csv(TAB_DIR / "stage4_mock_decontam_metrics.csv")
    mock_curve = pd.read_csv(TAB_DIR / "stage4_mock_dilution_curve.csv")
    vdf = pd.read_csv(TAB_DIR / "stage5_perturbation_verdicts.csv")
    dxbin_df = pd.read_csv(TAB_DIR / "stage5_dxbin_categorical_vs_ordinal.csv")

    a = km["cohort_a_baxter"]
    b = km["cohort_b_davis_oral"]
    c = km["cohort_c_karstens_mock"]
    s2 = km["stage2_beta_diversity"]
    s3 = km["stage3_da_and_nulls"]
    vc = km["stage5_perturbations"]["verdict_counts"]
    n_cand = int(len(vdf))

    # Extract dynamic inline prose values
    ad_raw = int(da_sum.loc[(da_sum["contrast"] == "adenoma_vs_normal") & (da_sum["method"] == "ANCOMBC2_Adjusted"), "n_fdr_lt_05"].iloc[0])
    ad_ss = int(da_sum.loc[(da_sum["contrast"] == "adenoma_vs_normal") & (da_sum["method"] == "ANCOMBC2_Adjusted"), "n_fdr_lt_05_passed_ss"].iloc[0])
    ca_raw = int(da_sum.loc[(da_sum["contrast"] == "cancer_vs_normal") & (da_sum["method"] == "ANCOMBC2_Adjusted"), "n_fdr_lt_05"].iloc[0])
    ca_ss = int(da_sum.loc[(da_sum["contrast"] == "cancer_vs_normal") & (da_sum["method"] == "ANCOMBC2_Adjusted"), "n_fdr_lt_05_passed_ss"].iloc[0])

    pooled_oral = oral_df[oral_df["batch"] == "pooled"]
    s_min = float(pooled_oral["pct_salter_reads_removed"].min())
    s_max = float(pooled_oral["pct_salter_reads_removed"].max())
    h_fp_pooled = int(pooled_oral["homd_proxy_flagged"].sum())

    d0_row = mock_curve.loc[mock_curve["sample_id"] == "D0"].iloc[0]
    d8_row = mock_curve.loc[mock_curve["sample_id"] == "D8"].iloc[0]
    blk_row = mock_curve.loc[mock_curve["sample_id"] == "Blank"].iloc[0]
    dec_rows = mock_m[mock_m["strategy"].str.startswith("decontam_freq")]
    dec_rec_min, dec_rec_max = float(dec_rows["recall"].min()), float(dec_rows["recall"].max())
    blk_m = mock_m.loc[mock_m["strategy"] == "naive_blank_subtraction"].iloc[0]

    robust_names = ", ".join(f"<code>{html.escape(g)}</code>" for g in km["stage5_perturbations"]["robust_genera"])

    # Tables
    perm_rows = []
    for _, r in perm_df[perm_df["term"].isin(["Model", "dx", "Site"])].iterrows():
        perm_rows.append(
            f"<tr><td><code>{html.escape(str(r['distance']))}</code></td>"
            f"<td><code>{html.escape(str(r['model']))}</code></td>"
            f"<td><code>{html.escape(str(r['term']))}</code></td>"
            f"<td class='num'><code>{r['R2']:.4f}</code></td>"
            f"<td class='num'><code>{r['F_stat']:.3f}</code></td>"
            f"<td class='num'><code>{fmt_p(float(r['p_value']))}</code></td></tr>"
        )

    disp_rows = []
    for _, r in disp_df.iterrows():
        disp_rows.append(
            f"<tr><td><code>{html.escape(str(r['distance']))}</code></td>"
            f"<td class='num'><code>{r['dx_F']:.3f}</code></td>"
            f"<td class='num'><code>{fmt_p(float(r['dx_p']))}</code></td>"
            f"<td class='num'><code>{fmt_p(float(r['pw_adenoma_normal_p']))}</code></td>"
            f"<td class='num'><code>{fmt_p(float(r['pw_cancer_normal_p']))}</code></td>"
            f"<td class='num'><code>{fmt_p(float(r['pw_cancer_adenoma_p']))}</code></td>"
            f"<td class='num'><code>{fmt_p(float(r['site_p']))}</code></td></tr>"
        )

    ws_rows = []
    for _, r in ws_disp_df[ws_disp_df["distance"].isin(["Aitchison_Genus", "BrayCurtis_Genus_Raw"])].iterrows():
        ws_rows.append(
            f"<tr><td><code>{html.escape(str(r['distance']))}</code></td>"
            f"<td><code>{html.escape(str(r['Site']))}</code></td>"
            f"<td class='num'><code>{int(r['n_samples'])}</code></td>"
            f"<td class='num'><code>{r['dx_F']:.3f}</code></td>"
            f"<td class='num'><code>{fmt_p(float(r['dx_p']))}</code></td></tr>"
        )

    da_rows = []
    for _, r in da_sum.iterrows():
        ss = "NA" if pd.isna(r["n_fdr_lt_05_passed_ss"]) else str(int(r["n_fdr_lt_05_passed_ss"]))
        da_rows.append(
            f"<tr><td><code>{html.escape(str(r['contrast']))}</code></td>"
            f"<td><code>{html.escape(str(r['method']))}</code></td>"
            f"<td class='num'><code>{int(r['n_tested'])}</code></td>"
            f"<td class='num'><code>{html.escape(str(int(r['n_p_lt_05'])))}</code></td>"
            f"<td class='num'><code>{html.escape(str(int(r['n_fdr_lt_05'])))}</code></td>"
            f"<td class='num'><code>{ss}</code></td></tr>"
        )

    null_rows = []
    for _, r in null_sum.iterrows():
        ss_txt = "NA" if pd.isna(r["median_fdr05_passed_ss"]) else f"{r['median_fdr05_passed_ss']:.0f} (FWER {r['fwer_passed_ss']:.2f})"
        null_rows.append(
            f"<tr><td><code>{html.escape(str(r['method']))}</code></td>"
            f"<td><code>{html.escape(str(r['null_scheme']))}</code></td>"
            f"<td class='num'><code>{int(r['B'])}</code></td>"
            f"<td class='num'><code>{r['median_fdr05']:.0f}</code></td>"
            f"<td class='num'><code>{r['fwer_fdr05']:.2f} [{r['fwer_ci95_low']:.2f},{r['fwer_ci95_high']:.2f}]</code></td>"
            f"<td class='num'><code>{r['mean_fpr_p05']:.4f} [{r['fpr_ci95_low']:.4f},{r['fpr_ci95_high']:.4f}]</code></td>"
            f"<td class='num'><code>{ss_txt}</code></td></tr>"
        )

    pc_rows = []
    for _, r in pc_df.iterrows():
        pc_rows.append(
            f"<tr><td><code>{html.escape(str(r['pseudocount']))}</code></td>"
            f"<td class='num'><code>{int(r['n_fdr05_cancer'])}</code></td>"
            f"<td class='num'><code>{r['spearman_rho_vs_0.5']:.4f}</code></td>"
            f"<td class='num'><code>{r['jaccard_vs_0.5']:.4f}</code></td></tr>"
        )

    oral_rows = []
    for _, r in oral_df.iterrows():
        oral_rows.append(
            f"<tr><td><code>{html.escape(str(r['mode']))}</code></td>"
            f"<td class='num'><code>{int(r['salter_proxy_flagged'])}</code></td>"
            f"<td class='num'><code>{int(r['homd_proxy_flagged'])}</code></td>"
            f"<td class='num'><code>{r['salter_proxy_agreement']:.4f} [{r['salter_proxy_agreement_ci95_low']:.3f},{r['salter_proxy_agreement_ci95_high']:.3f}]</code></td>"
            f"<td class='num'><code>{r['homd_proxy_preservation']:.4f} [{r['homd_proxy_preservation_ci95_low']:.3f},{r['homd_proxy_preservation_ci95_high']:.3f}]</code></td>"
            f"<td class='num'><code>{r['pct_salter_reads_removed']:.2f}%</code></td></tr>"
        )

    mock_rows = []
    for _, r in mock_m.iterrows():
        mock_rows.append(
            f"<tr><td><code>{html.escape(str(r['strategy']))}</code></td>"
            f"<td class='num'><code>{int(r['TP_contam'])}</code></td>"
            f"<td class='num'><code>{int(r['FP_mock_removed'])}/{c['n_exact_mock_asvs']}</code></td>"
            f"<td class='num'><code>{r['recall']:.4f} [{r['recall_ci95_low']:.3f},{r['recall_ci95_high']:.3f}]</code></td>"
            f"<td class='num'><code>{r['specificity_mock']:.4f} [{r['specificity_ci95_low']:.3f},{r['specificity_ci95_high']:.3f}]</code></td>"
            f"<td class='num'><code>{r['f1_score']:.4f}</code></td></tr>"
        )

    verdict_rows = []
    for _, r in vdf.iterrows():
        verdict_rows.append(
            f"<tr><td><code>{html.escape(str(r['taxon']))}</code></td>"
            f"<td class='num'><code>{r['ancombc2_lfc']:.3f}</code></td>"
            f"<td class='num'><code>{fmt_p(float(r['ancombc2_q']))}</code></td>"
            f"<td class='num'><code>{bool(r['ancombc2_passed_ss'])}</code></td>"
            f"<td class='num'><code>{int(r['n_methods_sig_of6'])}/6</code></td>"
            f"<td class='num'><code>{html.escape(str(r['clr_perts_q05']))}</code></td>"
            f"<td class='num'><code>{int(r['ancombc2_loso_q05_ss'])}/4</code></td>"
            f"<td class='num'><code>{bool(r['otu_concordant_q05'])}</code></td>"
            f"<td><code>{html.escape(str(r['verdict']))}</code></td></tr>"
        )

    dxbin_rows = []
    for _, r in dxbin_df.head(10).iterrows():
        dxbin_rows.append(
            f"<tr><td><code>{html.escape(str(r['taxon']))}</code></td>"
            f"<td class='num'><code>{r['est_HighRiskNormal']:.3f}</code></td>"
            f"<td class='num'><code>{r['est_Adenoma']:.3f}</code></td>"
            f"<td class='num'><code>{r['est_advAdenoma']:.3f}</code></td>"
            f"<td class='num'><code>{r['est_Cancer']:.3f}</code></td>"
            f"<td class='num'><code>{fmt_p(float(r['nonlinearity_p']))}</code></td></tr>"
        )

    hyp_rows = []
    for h in km["stage5_perturbations"]["headline_hypotheses"]:
        hyp_rows.append(
            f"<tr><td><strong>{html.escape(h['id'])}</strong></td>"
            f"<td>{html.escape(h['label'])}</td>"
            f"<td><code>{html.escape(h['verdict'])}</code></td>"
            f"<td>{html.escape(h['evidence'])}</td></tr>"
        )

    blind_items = "\n".join(f"<li>{html.escape(x)}</li>" for x in km["blind_spots"])
    untested_items = "\n".join(f"<li>{html.escape(x)}</li>" for x in km["untested_space"])

    ols_d = s3["ols_diagnostics_summary"]
    nonlin_s = km["stage5_perturbations"]["p4_nonlinearity_summary"]

    doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Microbiome Compositional Forensics Report (v2.0.0)</title>
<style>
  body {{
    font-family: Georgia, "Times New Roman", serif;
    font-size: 15.2px;
    line-height: 1.6;
    background: #e7e7e7;
    color: #4f4f4f;
    margin: 0;
    padding: 32px 20px 64px;
    text-shadow: 0 1px 0 rgba(255, 255, 255, 0.8);
  }}
  .page {{ max-width: 760px; margin: 0 auto; }}
  h1, h2, h3 {{ font-family: "Helvetica Neue", Helvetica, Arial, sans-serif; color: #222222; font-weight: 700; line-height: 1.25; }}
  h1 {{ font-size: 1.82em; margin-bottom: 0.35em; text-align: center; }}
  h2 {{ font-size: 1.26em; margin-top: 2.0em; border-bottom: 1px solid #c6c6c6; padding-bottom: 4px; }}
  h3 {{ font-size: 1.03em; margin-top: 1.2em; }}
  a {{ color: #d5000d; text-decoration: none; }}
  a:hover {{ text-decoration: underline; }}
  .title-block {{ text-align: center; margin-bottom: 24px; }}
  .meta-line {{ font-family: "Helvetica Neue", Helvetica, Arial, sans-serif; font-size: 0.86em; color: #555; margin: 4px 0; }}
  .print-btn {{ margin-top: 10px; padding: 5px 12px; font-size: 0.82em; font-family: "Helvetica Neue", Helvetica, Arial, sans-serif; background: #f8f8f8; border: 1px solid #bababa; border-radius: 4px; color: #222; cursor: pointer; text-shadow: none; }}
  .print-btn:hover {{ background: #ededed; }}
  .toc {{ font-size: 0.90em; margin: 16px 0 22px; }}
  .toc a {{ margin-right: 12px; white-space: nowrap; }}
  .alert {{ background: #f8f8f8; border: 1px solid #bababa; border-radius: 4px; padding: 12px 15px; margin: 16px 0; font-size: 0.93em; text-shadow: none; }}
  .kpi-grid {{ display: grid; grid-template-columns: repeat(4, 1fr); gap: 10px; margin: 16px 0; }}
  .kpi {{ background: #f8f8f8; border: 1px solid #bababa; border-radius: 4px; padding: 10px 8px; text-align: center; text-shadow: none; }}
  .kpi .val {{ font-family: "Helvetica Neue", Arial, sans-serif; font-size: 1.10em; font-weight: 700; color: #222; }}
  .kpi .lbl {{ font-family: "Helvetica Neue", Arial, sans-serif; font-size: 0.72em; color: #666; margin-top: 2px; }}
  .table-wrap {{ overflow-x: auto; margin: 14px 0 18px; }}
  table {{ width: 100%; border-collapse: collapse; font-family: "Helvetica Neue", Helvetica, Arial, sans-serif; font-size: 0.77em; background: #f8f8f8; border: 2px solid #d4d4d4; font-variant-numeric: tabular-nums; text-shadow: none; }}
  th, td {{ border: 1px solid #d4d4d4; padding: 5px 7px; text-align: left; vertical-align: top; }}
  th {{ background: #ebebeb; color: #222; font-weight: 700; }}
  td.num {{ text-align: right; white-space: nowrap; }}
  code {{ background: transparent; border: none; padding: 0; font-family: Consolas, "Liberation Mono", Menlo, monospace; font-size: 0.92em; color: #222222; text-shadow: none; }}
  figure {{ margin: 20px 0; background: #f8f8f8; border: 1px solid #bababa; border-radius: 4px; padding: 10px; text-shadow: none; }}
  figure img {{ width: 100%; height: auto; display: block; cursor: zoom-in; }}
  figcaption {{ font-family: "Helvetica Neue", Helvetica, Arial, sans-serif; font-size: 0.79em; color: #555; margin-top: 8px; line-height: 1.45; }}
  .lightbox {{ display: none; position: fixed; inset: 0; background: rgba(0, 0, 0, 0.88); z-index: 9999; align-items: center; justify-content: center; padding: 20px; cursor: zoom-out; text-shadow: none; }}
  .lightbox.open {{ display: flex; }}
  .lightbox img {{ max-width: 96vw; max-height: 94vh; background: #fff; border-radius: 3px; }}
  @media (max-width: 640px) {{ .kpi-grid {{ grid-template-columns: repeat(2, 1fr); }} }}
  @media print {{ body {{ background: #fff; padding: 0; text-shadow: none; }} .print-btn, .lightbox {{ display: none !important; }} figure, table {{ break-inside: avoid; }} }}
</style>
</head>
<body>
<div class="page">

  <div class="title-block">
    <h1>Microbiome Compositional Forensics Report</h1>
    <div class="meta-line">Mojtaba Rahmati &lt;mojtaba.rahmati.2001@gmail.com&gt;</div>
    <div class="meta-line">Repository: <code>{html.escape(km['project'])}</code> (<code>v{km['version']}</code>) &middot; Generated: <code>{html.escape(km['generated_at_utc'])}</code></div>
    <div class="meta-line">Cohorts: Baxter GLNE007 (PMID <code>27056827</code>) &middot; Davis/Proctor Oral 16S (PMID <code>30558773</code>, <code>29445129</code>) &middot; Karstens Mock (PMID <code>31164453</code>)</div>
    <div class="meta-line">Runtime: Python <code>{html.escape(km['python_version'])}</code> + R <code>{html.escape(km['r_version'])}</code> &middot; Raw manifest: <code>{km['manifest_total_bytes']}</code> bytes &middot; Peak RSS: <code>{km['peak_rss_gib']}</code> GiB &middot; Observed/Null Parity: <code>{s3['observed_null_param_parity']}</code></div>
    <button class="print-btn" onclick="window.print()">Print / Save PDF</button>
  </div>

  <p><strong>Summary.</strong> This study audits four recurring statistical traps in 16S rRNA microbiome analysis across three checksum-locked public cohorts (<code>{km['manifest_total_files']}</code> files, <code>{km['manifest_total_bytes'] / (1024*1024):.2f} MiB</code>). In Baxter GLNE007 (<code>N = {a['n_unique_patients']}</code> patients, <code>n = {a['n_complete_covariates']}</code> complete cases), recruitment site strongly confounds diagnosis (Cramer's <code>V = {a['site_dx_cramers_v']:.4f}</code>, <code>p = {fmt_p(a['site_dx_p'])}</code>). For the pre-specified primary distance (<code>{html.escape(s2['primary_distance'])}</code>), diagnosis remained significant under Site-blocked adjusted <code>PERMANOVA</code> (<code>p = {fmt_p(s2['aitchison_genus_blocks_dx']['p'])}</code>) alongside significant dispersion heterogeneity (<code>betadisper p = {fmt_p(s2['aitchison_genus_betadisper']['dx_p'])}</code>), while sensitivity distance <code>BrayCurtis_Genus_Raw</code> shifted from <code>p = {fmt_p(s2['bray_curtis_raw_unadj_dx']['p'])}</code> (unadjusted) to <code>p = {fmt_p(s2['bray_curtis_raw_adj_dx']['p'])}</code> (marginal adjusted). Under parity-matched <code>Site</code>-stratified nulls (<code>B_fast = {s3['B_fast_null']}</code>, <code>B_heavy = {s3['B_heavy_null']}</code>), <code>ANCOM-BC2</code> pseudo-count sensitivity (<code>passed_ss</code>) lowered median false positives from <code>{s3['ancombc2_raw_null_median']:.0f}</code> to <code>{s3['ancombc2_passed_ss_null_median']:.0f}</code> (residual FWER <code>{s3['ancombc2_passed_ss_null_fwer']:.2f}</code>, 95% CI <code>[{s3['ancombc2_passed_ss_null_fwer_ci95'][0]:.2f}, {s3['ancombc2_passed_ss_null_fwer_ci95'][1]:.2f}]</code>) and filtered adenoma hits from <code>{ad_raw}</code> to <code>{ad_ss}</code>. Under strict FDR-based internal robustness criteria (within-cohort only, not external validation), <code>{vc.get('ROBUST', 0)}/{n_cand}</code> union CRC genera passed all checks ({robust_names}).</p>

  <div class="kpi-grid">
    <div class="kpi"><div class="val"><code>{a['n_complete_covariates']}/{a['n_samples']}</code></div><div class="lbl">Baxter Complete Cases</div></div>
    <div class="kpi"><div class="val"><code>{a['site_dx_cramers_v']:.3f}</code></div><div class="lbl">Site &times; dx Cramer's V</div></div>
    <div class="kpi"><div class="val"><code>{s3['ancombc2_raw_null_median']:.0f} &rarr; {s3['ancombc2_passed_ss_null_median']:.0f}</code></div><div class="lbl">ABC2 Null Med FP (FWER {s3['ancombc2_passed_ss_null_fwer']:.2f})</div></div>
    <div class="kpi"><div class="val"><code>{vc.get('ROBUST', 0)}/{n_cand}</code></div><div class="lbl">Internal ROBUST Genera</div></div>
  </div>

  <div class="toc">
    <strong>Table of contents.</strong>
    <a href="#sec1">1. Design &amp; Forensics</a>
    <a href="#sec2">2. Beta-Diversity &amp; Dispersion</a>
    <a href="#sec3">3. Compositional DA &amp; Nulls</a>
    <a href="#sec4">4. Kitome &amp; decontam</a>
    <a href="#sec5">5. Perturbations &amp; Verdicts</a>
    <a href="#sec6">6. Limitations and Untested Space</a>
    <a href="#sec7">7. References</a>
  </div>

  <h2 id="sec1">1. Study Design and Pre-Modeling Forensics</h2>
  <p>All <code>{km['manifest_total_files']}</code> raw inputs were verified against exact byte lengths and <code>SHA-256</code> digests in <code>data/raw/manifest_sha256.json</code>. Pre-modeling checks (<code>bio-metadata-forensics v3.0</code>) flagged <code>BLOCKER = {km['stage1_severity_counts']['BLOCKER']}</code>, <code>MAJOR = {km['stage1_severity_counts']['MAJOR']}</code>, and <code>MINOR = {km['stage1_severity_counts']['MINOR']}</code>.</p>
  <div class="alert">
    <strong>Pre-modeling pitfalls caught before statistics ran:</strong>
    <ul>
      <li><strong>Classic Mac line endings:</strong> Baxter <code>metadata.tsv</code> uses bare <code>\\r</code> separators, normalized via <code>read_tsv_universal_newlines()</code>.</li>
      <li><strong>Trailing-tab mothur columns:</strong> Both Baxter <code>.shared</code> files ended with an all-<code>NaN</code> trailing column, stripped before integer checks.</li>
      <li><strong>Sentinel zero anthropometrics:</strong> Patient <code>2495653</code> carried <code>Height = Weight = BMI = 0.0</code> and patient <code>2611670</code> had missing <code>BMI</code>, yielding <code>n = {a['n_complete_covariates']}</code> complete cases.</li>
      <li><strong>Cohort B pooling &amp; Excel traps:</strong> Excluding <code>1</code> Excel <code>#NAME?</code> replicate, <code>21</code> <code>R04</code> PCR replicates, <code>tube</code> extractions, and outlier <code>P1104C08703R00</code> yielded <code>n = {b['n_plate_r00_clean']}</code> clean libraries (<code>{b['n_true_samples']}</code> biological, <code>{b['n_controls']}</code> blanks, <code>{b['n_plates']}</code> plates).</li>
    </ul>
  </div>
  <p>In Cohort A, collapsing <code>{a['n_raw_otus']:,}</code> raw OTUs into <code>{a['n_genera_total']}</code> genera (<code>{a['n_genera_prev10']}</code> at <code>&ge; 10%</code> prevalence; <code>{a['n_nonzero_sub_taxa']}</code> non-zero in the author subsampled+filtered file with depth <code>{a['subsample_depth_min']:,}</code> to <code>{a['subsample_depth_max']:,}</code>) conserved 100% of <code>{a['total_reads']:,}</code> reads. The core design matrix (<code>dx + Site + Age + Gender + BMI</code>, reference <code>normal</code>) had full rank (<code>{a['design_rank']}</code>) and max <code>VIF = {a['max_vif']:.3f}</code>.</p>

  <figure>
    <img src="figures/fig01_metadata_and_site_confounding.png" alt="Metadata and Site confounding diagnostics in Baxter GLNE007" onclick="openLightbox(this)">
    <figcaption><strong>Figure 1.</strong> Cohort A (Baxter GLNE007, <code>n = {a['n_samples']}</code>) pre-modeling diagnostics: recruitment skew across clinical sites, library depth by site (Kruskal <code>p = {a['lib_size_site_kruskal_p']:.3f}</code>, min <code>{a['lib_size_min']:,}</code> reads), and Aitchison PCA variance explained.</figcaption>
  </figure>

  <h2 id="sec2">2. Beta-Diversity: Site-Blocked PERMANOVA vs. Dispersion (H2)</h2>
  <p>Four <code>vegan::adonis2</code> specifications (<code>{s2['permutations']}</code> permutations) were evaluated across five distance matrices on <code>n = {a['n_complete_covariates']}</code> complete cases, including covariate-adjusted Site-blocked permutations (<code>adjusted_blocks_site</code> via <code>permute::how(blocks = Site)</code>). Pre-specified primary distance: <code>{html.escape(s2['primary_distance'])}</code>.</p>
  <div class="table-wrap">
    <table>
      <thead><tr><th>Distance</th><th>Model</th><th>Term</th><th class="num">R&sup2;</th><th class="num">F</th><th class="num">p-value</th></tr></thead>
      <tbody>{''.join(perm_rows)}</tbody>
    </table>
  </div>
  <h3>Global, Pairwise, and Within-Site Dispersion (<code>betadisper</code>)</h3>
  <div class="table-wrap">
    <table>
      <thead><tr><th>Distance</th><th class="num">dx F</th><th class="num">dx p</th><th class="num">Ad-N p</th><th class="num">Ca-N p</th><th class="num">Ca-Ad p</th><th class="num">Site p</th></tr></thead>
      <tbody>{''.join(disp_rows)}</tbody>
    </table>
  </div>
  <div class="table-wrap">
    <table>
      <thead><tr><th>Distance</th><th>Site</th><th class="num">n</th><th class="num">dx F</th><th class="num">dx p</th></tr></thead>
      <tbody>{''.join(ws_rows)}</tbody>
    </table>
  </div>

  <figure>
    <img src="figures/fig02_permanova_vs_betadisper.png" alt="PERMANOVA versus betadisper comparison across five distance matrices" onclick="openLightbox(this)">
    <figcaption><strong>Figure 2.</strong> Stage 2 beta-diversity audit (<code>n = {a['n_complete_covariates']}</code>, <code>{s2['permutations']}</code> permutations): Site-blocked adjusted <code>dx</code> vs. unadjusted <code>dx</code> and <code>Site</code> <code>R&sup2;</code>, Bray-Curtis dispersion with pairwise p-value, and Aitchison genus PCA.</figcaption>
  </figure>

  <h2 id="sec3">3. Compositional DA, Sensitivity &amp; Parity-Matched Nulls (H1)</h2>
  <p>Ten differential abundance workflows were evaluated on the exact <code>{a['n_genera_prev10']}</code>-genus universe (<code>n = {a['n_complete_covariates']}</code>), adding heteroskedasticity-consistent <code>CLR_OLS_Adjusted_HC3</code>, <code>LinDA_Adjusted</code> (mode bias <code>{s3['linda_mode_bias_cancer']:.4f}</code>), <code>Rarefied_Wilcoxon_Active87</code>, and equal-depth <code>Pure_Rarefied_Wilcoxon</code> (depth <code>{a['pure_rarefaction_depth']:,}</code>). Cancer-vs-normal Jaccard overlap ranged from <code>{s3['jaccard_min']:.2f}</code> to <code>{s3['jaccard_max']:.2f}</code>.</p>
  <div class="table-wrap">
    <table>
      <thead><tr><th>Contrast</th><th>Method</th><th class="num">n Tested</th><th class="num">Hits (&alpha;=0.05)</th><th class="num">BH Hits (&alpha;=0.05)</th><th class="num">passed_ss</th></tr></thead>
      <tbody>{''.join(da_rows)}</tbody>
    </table>
  </div>
  <h3>Parity-Matched Null Calibration (95% Confidence Intervals)</h3>
  <p>Both observed and null runs used identical settings (<code>ANCOM-BC2</code>: <code>struc_zero = TRUE, neg_lb = TRUE, pseudo_sens = TRUE</code>; <code>ALDEx2</code>: <code>mc.samples = {s3['aldex2_mc_samples']}</code>). Linear models were additionally calibrated under Freedman-Lane residual permutations within <code>Site</code> (<code>B = {s3['B_fast_null']}</code>). For the author subsampled+filtered table, empirical null FPR was <code>{s3['rarefied_common115_fpr']:.4f}</code> on the padded 115-genus Common Universe vs. <code>{s3['rarefied_active87_fpr']:.4f}</code> on the 87-genus Active Universe.</p>
  <div class="table-wrap">
    <table>
      <thead><tr><th>Method</th><th>Null Scheme</th><th class="num">B</th><th class="num">Med FP</th><th class="num">FWER [95% CI]</th><th class="num">Mean FPR [95% CI]</th><th class="num">passed_ss</th></tr></thead>
      <tbody>{''.join(null_rows)}</tbody>
    </table>
  </div>
  <h3>OLS Diagnostics &amp; Pseudocount Sensitivity</h3>
  <p>Across the <code>{a['n_genera_prev10']}</code> genera, Breusch-Pagan heteroskedasticity flagged <code>{ols_d['n_bp_fdr05']}</code> genera (<code>FDR &lt; 0.05</code>), Shapiro-Wilk flagged <code>{ols_d['n_shapiro_fdr05']}</code>, median <code>SE_HC3 / SE_OLS</code> was <code>{ols_d['median_se_ratio_hc3_ols']:.4f}</code>, and OLS vs. HC3 agreed on <code>{ols_d['n_ols_hc3_agree_fdr05']}/{a['n_genera_prev10']}</code> genera at <code>FDR &lt; 0.05</code>.</p>
  <div class="table-wrap">
    <table>
      <thead><tr><th>Pseudocount / Replacement</th><th class="num">Cancer FDR &lt; 0.05</th><th class="num">Spearman rho vs 0.5</th><th class="num">Jaccard vs 0.5</th></tr></thead>
      <tbody>{''.join(pc_rows)}</tbody>
    </table>
  </div>

  <figure>
    <img src="figures/fig03_compositional_da_and_nulls.png" alt="Cross-method DA comparison, Jaccard heatmap, and parity-matched null calibration" onclick="openLightbox(this)">
    <figcaption><strong>Figure 3.</strong> Stage 3 DA benchmark (<code>{a['n_genera_prev10']}</code> genera, <code>n = {a['n_complete_covariates']}</code>): (A) discoveries across methods (<code>ANCOM-BC2 passed_ss</code>: cancer <code>{ca_raw}&rarr;{ca_ss}</code>, adenoma <code>{ad_raw}&rarr;{ad_ss}</code>), (B) Jaccard overlap, and (C) parity-matched null FPR with 95% CIs.</figcaption>
  </figure>

  <h2 id="sec4">4. Kitome Decontamination: Proxy Reference &amp; Mock Titration (H3)</h2>
  <p><strong>Cohort B (Reference-based Proxy Benchmark, NOT definitive ground truth):</strong> Salter (2014) and HOMD reference lists leave <code>{b['n_both_asvs']}</code> ASVs in <code>Both</code> and <code>{b['n_neither_asvs']}</code> in <code>Neither</code> (<code>{b['pct_unclassifiable_asvs']:.2f}%</code> unclassifiable). Metrics below therefore report reference agreement with exact 95% Clopper-Pearson CIs rather than true sample-level sensitivity or specificity.</p>
  <div class="table-wrap">
    <table>
      <thead><tr><th>Oral 16S Mode</th><th class="num">Salter Flagged</th><th class="num">HOMD Flagged</th><th class="num">Salter Agreement [95% CI]</th><th class="num">HOMD Preservation [95% CI]</th><th class="num">Salter Reads Rm</th></tr></thead>
      <tbody>{''.join(oral_rows)}</tbody>
    </table>
  </div>
  <p><strong>Cohort C (Mock Dilution Titration, <code>n_blanks = {c['n_blanks']}</code>, frequency mode only):</strong> Prevalence-mode <code>decontam</code> is unavailable with a single blank. Mock share fell from <code>{d0_row['mock_exact9_pct']:.2f}%</code> at <code>D0</code> to <code>{d8_row['mock_exact9_pct']:.2f}%</code> at <code>D8</code> and <code>{blk_row['mock_exact9_pct']:.2f}%</code> in the blank. Across thresholds <code>0.1</code> to <code>0.5</code>, <code>decontam</code> recall stayed low (<code>{dec_rec_min:.4f}</code> to <code>{dec_rec_max:.4f}</code>) while preserving all <code>{c['n_exact_mock_asvs']}/{c['n_exact_mock_asvs']}</code> mock ASVs, whereas naive blank subtraction removed <code>{int(blk_m['FP_mock_removed'])}/{c['n_exact_mock_asvs']}</code> true mock ASVs via cross-talk (specificity <code>{blk_m['specificity_mock']:.4f}</code>, 95% CI <code>[{blk_m['specificity_ci95_low']:.3f}, {blk_m['specificity_ci95_high']:.3f}]</code>).</p>
  <div class="table-wrap">
    <table>
      <thead><tr><th>Mock Dilution Strategy</th><th class="num">TP Contam</th><th class="num">FP Mock</th><th class="num">Recall [95% CI]</th><th class="num">Mock Spec. [95% CI]</th><th class="num">F1</th></tr></thead>
      <tbody>{''.join(mock_rows)}</tbody>
    </table>
  </div>

  <figure>
    <img src="figures/fig04_decontam_kitome_benchmark.png" alt="Kitome decontamination benchmarks on oral proxy reference and mock dilution cohorts" onclick="openLightbox(this)">
    <figcaption><strong>Figure 4.</strong> Stage 4 decontamination audit: (A) Cohort B Reference-based Proxy Benchmark (pooled modes flagged <code>{s_min:.2f}%-{s_max:.2f}%</code> of Salter-proxy reads; <code>{h_fp_pooled}/{b['n_homd_only_asvs']}</code> HOMD-proxy ASVs flagged), (B) Cohort C dilution titration, and (C) Cohort C mock specificity vs. recall with exact 95% Clopper-Pearson CIs.</figcaption>
  </figure>

  <h2 id="sec5">5. Internal Perturbations, Stage Model &amp; Verdicts (H4)</h2>
  <p>All <code>{n_cand}</code> union CRC candidate genera were audited under within-cohort sensitivity analysis (<strong>not external validation</strong>). The <code>ROBUST</code> tier requires passing <code>ANCOM-BC2 (q &lt; 0.05 &amp; passed_ss)</code>, <code>ALDEx2 (q &lt; 0.05)</code>, <code>CLR_OLS_Adjusted (q &lt; 0.05)</code>, 100% of applicable CLR perturbations at <code>FDR q &lt; 0.05</code>, 4/4 parity-matched <code>ANCOM-BC2 LOSO (q &lt; 0.05 &amp; passed_ss)</code>, and <code>OTU-level Concordance (q &lt; 0.05)</code>.</p>
  <div class="table-wrap">
    <table>
      <thead><tr><th>ID</th><th>Headline Hypothesis</th><th>Verdict</th><th>Evidence Summary</th></tr></thead>
      <tbody>{''.join(hyp_rows)}</tbody>
    </table>
  </div>
  <div class="table-wrap">
    <table>
      <thead><tr><th>Taxon</th><th class="num">ABC2 LFC</th><th class="num">q-value</th><th class="num">passed_ss</th><th class="num">Methods</th><th class="num">CLR (q&lt;.05)</th><th class="num">LOSO (q+ss)</th><th class="num">OTU Conc.</th><th>Internal Tier</th></tr></thead>
      <tbody>{''.join(verdict_rows)}</tbody>
    </table>
  </div>
  <h3>Ordinal vs. Categorical 5-Tier Stage Modeling (Top 10 by Categorical Cancer q)</h3>
  <p>Testing linear equal-spacing coding (<code>0..4</code>) against a 5-level categorical factor (reference <code>Normal</code>) via nested F-test found non-linear departure in <code>{nonlin_s['n_candidates_nonlin_p05']}/{n_cand}</code> candidate genera at nominal <code>p &lt; 0.05</code> (<code>{nonlin_s['n_candidates_nonlin_q05']}/{n_cand}</code> at <code>FDR &lt; 0.05</code>).</p>
  <div class="table-wrap">
    <table>
      <thead><tr><th>Taxon</th><th class="num">HR Normal</th><th class="num">Adenoma</th><th class="num">adv Adenoma</th><th class="num">Cancer</th><th class="num">Nonlin. F-test p</th></tr></thead>
      <tbody>{''.join(dxbin_rows)}</tbody>
    </table>
  </div>

  <figure>
    <img src="figures/fig05_perturbation_verdict_matrix.png" alt="Perturbation stability heatmap and four-tier internal verdicts for 18 union CRC genera" onclick="openLightbox(this)">
    <figcaption><strong>Figure 5.</strong> Stage 5 internal robustness matrix across <code>{n_cand}</code> union CRC genera (within-cohort sensitivity; not external validation), including categorical cancer contrast, parity-matched <code>ANCOM-BC2 passed_ss</code>, and <code>OTU-level Concordance</code>.</figcaption>
  </figure>

  <h2 id="sec6">6. Limitations and Untested Space</h2>
  <div class="alert">
    <strong>Pre-modeling blind spots (Stage 01):</strong>
    <ul>{blind_items}</ul>
    <strong>Scientific untested space (Stage 02):</strong>
    <ul>{untested_items}</ul>
  </div>

  <h2 id="sec7">7. Primary References</h2>
  <ul>
    <li>Baxter NT, Ruffin MT 4th, Rogers MAM, Schloss PD. <em>Genome Medicine</em> 2016; 8:37 (<code>PMID 27056827</code>).</li>
    <li>Davis NM, Proctor DM, Holmes SP, Relman DA, Callahan BJ. <em>Microbiome</em> 2018; 6:226 (<code>PMID 30558773</code>).</li>
    <li>Proctor DM et al. <em>Nature Communications</em> 2018; 9:681 (<code>PMID 29445129</code>).</li>
    <li>Karstens L et al. <em>mSystems</em> 2019; 4(4):e00290-19 (<code>PMID 31164453</code>).</li>
    <li>Lin H, Peddada SD. <em>Nature Methods</em> 2024; 21:83-91 (<code>PMID 38158428</code>).</li>
    <li>Zhou H, He K, Chen J, Zhang X. <em>Genome Biology</em> 2022; 23:95 (LinDA; <code>PMID 35421996</code>).</li>
    <li>Nearing JT et al. <em>Nature Communications</em> 2022; 13:342 (<code>PMID 35039521</code>).</li>
    <li>Gloor GB et al. <em>Frontiers in Microbiology</em> 2017; 8:2224 (<code>PMID 29187837</code>).</li>
    <li>Salter SJ et al. <em>BMC Biology</em> 2014; 12:87 (<code>PMID 25387460</code>).</li>
    <li>Anderson MJ, Walsh DCI. <em>Ecological Monographs</em> 2013; 83(4):557-574.</li>
    <li>Zaneveld JR, McMinds R, Vega Thurber R. <em>Nature Microbiology</em> 2017; 2:17121 (<code>PMID 28836573</code>).</li>
  </ul>

</div>
<div class="lightbox" id="lightbox" onclick="closeLightbox()"><img id="lightbox-img" src="" alt="Expanded figure"></div>
<script>
function openLightbox(el) {{ document.getElementById('lightbox-img').src = el.src; document.getElementById('lightbox').classList.add('open'); }}
function closeLightbox() {{ document.getElementById('lightbox').classList.remove('open'); }}
document.addEventListener('keydown', function(e) {{ if (e.key === 'Escape') closeLightbox(); }});
</script>
</body>
</html>
"""
    OUT_HTML.write_text(doc, encoding="utf-8")
    print(f"[OK] Wrote {OUT_HTML}")


def main() -> int:
    km = build_key_metrics()
    render_html(km)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
