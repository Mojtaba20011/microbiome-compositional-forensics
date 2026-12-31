"""Stage 6: Emit single-source key_metrics.json and build DocOnce Tactile Black results/report.html."""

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
    da_sum = pd.read_csv(TAB_DIR / "stage3_da_method_summary.csv")
    null_sum = pd.read_csv(TAB_DIR / "stage3_null_summary.csv")
    oral_df = pd.read_csv(TAB_DIR / "stage4_oral_decontam_benchmark.csv")
    mock_m = pd.read_csv(TAB_DIR / "stage4_mock_decontam_metrics.csv")
    mock_curve = pd.read_csv(TAB_DIR / "stage4_mock_dilution_curve.csv")
    vdf = pd.read_csv(TAB_DIR / "stage5_perturbation_verdicts.csv")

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
            "site_F": round(float(row["site_F"]), 3),
            "site_p": float(row["site_p"]),
            "mean_normal": round(float(row["mean_dist_normal"]), 3),
            "mean_adenoma": round(float(row["mean_dist_adenoma"]), 3),
            "mean_cancer": round(float(row["mean_dist_cancer"]), 3),
        }

    null_cal = pd.read_csv(TAB_DIR / "stage3_null_calibration.csv")
    ab_ss_null = null_cal.loc[null_cal["method"] == "ANCOMBC2_Adjusted", "n_fdr05_passed_ss"].dropna()
    ab_ss_null_mean = round(float(ab_ss_null.mean()), 2)
    ab_ss_null_max = int(ab_ss_null.max())
    ab_ss_null_fwer = round(float((ab_ss_null > 0).mean()), 4)
    raref_fpr_raw = float(null_sum.loc[null_sum["method"] == "Rarefied_Wilcoxon", "mean_fpr_p05"].iloc[0])
    raref_fpr_active87 = round(raref_fpr_raw * (int(a["n_genera_prev10"]) / int(da_js["n_nonzero_sub_taxa"])), 4)

    km = {
        "schema_version": "3.0",
        "generated_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "project": "microbiome-compositional-forensics",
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
            "total_reads": int(a["total_reads"]),
            "lib_size_min": int(a["lib_size_min"]),
            "lib_size_median": float(a["lib_size_median"]),
            "lib_size_max": int(a["lib_size_max"]),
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
            "n_samples_raw": int(b["n_samples_raw"]),
            "n_taxa_raw": int(b["n_taxa_raw"]),
            "n_plate_r00_clean": int(b["n_plate_r00_excl_outlier"]),
            "n_true_samples": int(dec_js["cohort_b_oral"]["n_true_samples"]),
            "n_controls": int(b["n_plate_r00_controls"]),
            "n_plates": int(b["n_unique_plates_in_plate_r00"]),
            "n_salter_only_asvs": int(dec_js["cohort_b_oral"]["n_salter_only_asvs"]),
            "n_homd_only_asvs": int(dec_js["cohort_b_oral"]["n_homd_only_asvs"]),
            "oral_benchmark": oral_df.to_dict(orient="records"),
        },
        "cohort_c_karstens_mock": {
            "n_samples": int(c["n_samples"]),
            "n_taxa_raw": int(c["n_taxa"]),
            "n_taxa_evaluated": int(dec_js["cohort_c_mock"]["n_taxa_in_dilutions"]),
            "n_exact_mock_asvs": int(dec_js["cohort_c_mock"]["n_exact_mock_asvs"]),
            "n_true_contam_asvs": int(dec_js["cohort_c_mock"]["n_true_contaminant_asvs"]),
            "dilution_curve": mock_curve.to_dict(orient="records"),
            "decontam_metrics": mock_m.to_dict(orient="records"),
        },
        "stage2_beta_diversity": {
            "permutations": int(beta_js["permutations"]),
            "aitchison_pca_var_pc1_pc2": beta_js["aitchison_pca_var_pc1_pc2"],
            "bray_curtis_raw_unadj_dx": get_perm("BrayCurtis_Genus_Raw", "unadjusted_dx"),
            "bray_curtis_raw_adj_dx": get_perm("BrayCurtis_Genus_Raw", "adjusted_margin", "dx"),
            "bray_curtis_raw_adj_site": get_perm("BrayCurtis_Genus_Raw", "adjusted_margin", "Site"),
            "bray_curtis_raw_betadisper": get_disp("BrayCurtis_Genus_Raw"),
            "aitchison_genus_unadj_dx": get_perm("Aitchison_Genus", "unadjusted_dx"),
            "aitchison_genus_adj_dx": get_perm("Aitchison_Genus", "adjusted_margin", "dx"),
            "aitchison_genus_adj_site": get_perm("Aitchison_Genus", "adjusted_margin", "Site"),
            "aitchison_genus_betadisper": get_disp("Aitchison_Genus"),
            "jaccard_genus_adj_dx": get_perm("Jaccard_Genus_Raw", "adjusted_margin", "dx"),
            "jaccard_genus_betadisper": get_disp("Jaccard_Genus_Raw"),
            "aitchison_otu_adj_dx": get_perm("Aitchison_OTU_Sensitivity", "adjusted_margin", "dx"),
            "aitchison_otu_betadisper": get_disp("Aitchison_OTU_Sensitivity"),
        },
        "stage3_da_and_nulls": {
            "da_method_summary": da_sum.to_dict(orient="records"),
            "null_summary": null_sum.to_dict(orient="records"),
            "ancombc2_passed_ss_null_mean": ab_ss_null_mean,
            "ancombc2_passed_ss_null_max": ab_ss_null_max,
            "ancombc2_passed_ss_null_fwer": ab_ss_null_fwer,
            "rarefied_wilcoxon_active87_fpr": raref_fpr_active87,
            "ancombc2_cancer_hits": da_js["ancombc2_cancer_hits"],
        },
        "stage5_perturbations": {
            "p3_hrnormal_vs_normal_fdr05": int(p5_js["p3_hrnormal_vs_normal"]["n_genera_fdr05"]),
            "p3_hrnormal_vs_normal_p05": int(p5_js["p3_hrnormal_vs_normal"]["n_genera_p05"]),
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
    da_sum = pd.read_csv(TAB_DIR / "stage3_da_method_summary.csv")
    null_sum = pd.read_csv(TAB_DIR / "stage3_null_summary.csv")
    oral_df = pd.read_csv(TAB_DIR / "stage4_oral_decontam_benchmark.csv")
    mock_m = pd.read_csv(TAB_DIR / "stage4_mock_decontam_metrics.csv")
    mock_curve = pd.read_csv(TAB_DIR / "stage4_mock_dilution_curve.csv")
    vdf = pd.read_csv(TAB_DIR / "stage5_perturbation_verdicts.csv")

    a = km["cohort_a_baxter"]
    b = km["cohort_b_davis_oral"]
    c = km["cohort_c_karstens_mock"]
    s2 = km["stage2_beta_diversity"]
    vc = km["stage5_perturbations"]["verdict_counts"]

    # Build table rows
    perm_rows = []
    for _, r in perm_df[perm_df["model"].isin(["unadjusted_dx", "adjusted_margin"]) & perm_df["term"].isin(["Model", "dx", "Site"])].iterrows():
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
            f"<td class='num'><code>{r['mean_dist_normal']:.3f}</code></td>"
            f"<td class='num'><code>{r['mean_dist_adenoma']:.3f}</code></td>"
            f"<td class='num'><code>{r['mean_dist_cancer']:.3f}</code></td>"
            f"<td class='num'><code>{fmt_p(float(r['site_p']))}</code></td></tr>"
        )

    da_rows = []
    for _, r in da_sum.iterrows():
        ss = "NA" if pd.isna(r["n_fdr_lt_05_passed_ss"]) else str(int(r["n_fdr_lt_05_passed_ss"]))
        da_rows.append(
            f"<tr><td><code>{html.escape(str(r['contrast']))}</code></td>"
            f"<td><code>{html.escape(str(r['method']))}</code></td>"
            f"<td class='num'><code>{int(r['n_p_lt_05'])}</code></td>"
            f"<td class='num'><code>{int(r['n_fdr_lt_05'])}</code></td>"
            f"<td class='num'><code>{ss}</code></td></tr>"
        )

    null_rows = []
    for _, r in null_sum.iterrows():
        ss = "NA" if pd.isna(r["median_fdr05_passed_ss"]) else f"{r['median_fdr05_passed_ss']:.0f}"
        null_rows.append(
            f"<tr><td><code>{html.escape(str(r['method']))}</code></td>"
            f"<td class='num'><code>{int(r['B'])}</code></td>"
            f"<td class='num'><code>{r['median_fdr05']:.0f}</code></td>"
            f"<td class='num'><code>{r['mean_fdr05']:.2f}</code></td>"
            f"<td class='num'><code>{int(r['max_fdr05'])}</code></td>"
            f"<td class='num'><code>{ss}</code></td>"
            f"<td class='num'><code>{r['mean_fpr_p05']:.4f}</code></td></tr>"
        )

    oral_rows = []
    for _, r in oral_df.iterrows():
        oral_rows.append(
            f"<tr><td><code>{html.escape(str(r['mode']))}</code></td>"
            f"<td class='num'><code>{int(r['TP_salter'])}</code></td>"
            f"<td class='num'><code>{int(r['FP_homd'])}</code></td>"
            f"<td class='num'><code>{r['sensitivity']:.4f}</code></td>"
            f"<td class='num'><code>{r['specificity']:.4f}</code></td>"
            f"<td class='num'><code>{r['pct_salter_reads_removed']:.2f}%</code></td>"
            f"<td class='num'><code>{r['pct_homd_reads_removed']:.2f}%</code></td></tr>"
        )

    mock_rows = []
    for _, r in mock_m.iterrows():
        mock_rows.append(
            f"<tr><td><code>{html.escape(str(r['strategy']))}</code></td>"
            f"<td class='num'><code>{int(r['TP_contam'])}</code></td>"
            f"<td class='num'><code>{int(r['FP_mock_removed'])}/9</code></td>"
            f"<td class='num'><code>{r['precision']:.4f}</code></td>"
            f"<td class='num'><code>{r['recall']:.4f}</code></td>"
            f"<td class='num'><code>{r['f1_score']:.4f}</code></td>"
            f"<td class='num'><code>{r['specificity_mock']:.4f}</code></td></tr>"
        )

    verdict_rows = []
    for _, r in vdf.iterrows():
        verdict_rows.append(
            f"<tr><td><code>{html.escape(str(r['taxon']))}</code></td>"
            f"<td class='num'><code>{r['ancombc2_lfc']:.3f}</code></td>"
            f"<td class='num'><code>{fmt_p(float(r['ancombc2_q']))}</code></td>"
            f"<td class='num'><code>{bool(r['ancombc2_passed_ss'])}</code></td>"
            f"<td class='num'><code>{int(r['n_methods_sig_of6'])}/6</code></td>"
            f"<td class='num'><code>{html.escape(str(r['clr_perts_p05']))}</code></td>"
            f"<td class='num'><code>{int(r['ancombc2_loso_p05'])}/4</code></td>"
            f"<td class='num'><code>{bool(r['otu_replicated_q05'])}</code></td>"
            f"<td><code>{html.escape(str(r['verdict']))}</code></td></tr>"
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

    doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Microbiome Compositional Forensics Report</title>
<style>
  body {{
    font-family: Georgia, "Times New Roman", serif;
    font-size: 15.5px;
    line-height: 1.62;
    background: #e7e7e7;
    color: #4f4f4f;
    margin: 0;
    padding: 32px 20px 64px;
    text-shadow: 0 1px 0 rgba(255, 255, 255, 0.8);
  }}
  .page {{
    max-width: 760px;
    margin: 0 auto;
  }}
  h1, h2, h3 {{
    font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    color: #222222;
    font-weight: 700;
    line-height: 1.25;
  }}
  h1 {{ font-size: 1.85em; margin-bottom: 0.35em; text-align: center; }}
  h2 {{ font-size: 1.28em; margin-top: 2.1em; border-bottom: 1px solid #c6c6c6; padding-bottom: 4px; }}
  h3 {{ font-size: 1.05em; margin-top: 1.3em; }}
  a {{ color: #d5000d; text-decoration: none; }}
  a:hover {{ text-decoration: underline; }}
  .title-block {{ text-align: center; margin-bottom: 24px; }}
  .meta-line {{ font-family: "Helvetica Neue", Helvetica, Arial, sans-serif; font-size: 0.88em; color: #555; margin: 4px 0; }}
  .print-btn {{
    margin-top: 10px;
    padding: 5px 12px;
    font-size: 0.82em;
    font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    background: #f8f8f8;
    border: 1px solid #bababa;
    border-radius: 4px;
    color: #222;
    cursor: pointer;
    text-shadow: none;
  }}
  .print-btn:hover {{ background: #ededed; }}
  .toc {{ font-size: 0.92em; margin: 16px 0 22px; }}
  .toc a {{ margin-right: 12px; white-space: nowrap; }}
  .alert {{
    background: #f8f8f8;
    border: 1px solid #bababa;
    border-radius: 4px;
    padding: 12px 15px;
    margin: 16px 0;
    font-size: 0.94em;
    text-shadow: none;
  }}
  .kpi-grid {{
    display: grid;
    grid-template-columns: repeat(4, 1fr);
    gap: 10px;
    margin: 16px 0;
  }}
  .kpi {{
    background: #f8f8f8;
    border: 1px solid #bababa;
    border-radius: 4px;
    padding: 10px 8px;
    text-align: center;
    text-shadow: none;
  }}
  .kpi .val {{ font-family: "Helvetica Neue", Arial, sans-serif; font-size: 1.15em; font-weight: 700; color: #222; }}
  .kpi .lbl {{ font-family: "Helvetica Neue", Arial, sans-serif; font-size: 0.72em; color: #666; margin-top: 2px; }}
  .table-wrap {{ overflow-x: auto; margin: 14px 0 18px; }}
  table {{
    width: 100%;
    border-collapse: collapse;
    font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    font-size: 0.80em;
    background: #f8f8f8;
    border: 2px solid #d4d4d4;
    font-variant-numeric: tabular-nums;
    text-shadow: none;
  }}
  th, td {{
    border: 1px solid #d4d4d4;
    padding: 6px 8px;
    text-align: left;
    vertical-align: top;
  }}
  th {{ background: #ebebeb; color: #222; font-weight: 700; }}
  td.num {{ text-align: right; white-space: nowrap; }}
  code {{
    background: transparent;
    border: none;
    padding: 0;
    font-family: Consolas, "Liberation Mono", Menlo, monospace;
    font-size: 0.92em;
    color: #222222;
    text-shadow: none;
  }}
  figure {{
    margin: 20px 0;
    background: #f8f8f8;
    border: 1px solid #bababa;
    border-radius: 4px;
    padding: 10px;
    text-shadow: none;
  }}
  figure img {{
    width: 100%;
    height: auto;
    display: block;
    cursor: zoom-in;
  }}
  figcaption {{
    font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    font-size: 0.80em;
    color: #555;
    margin-top: 8px;
    line-height: 1.45;
  }}
  .lightbox {{
    display: none;
    position: fixed;
    inset: 0;
    background: rgba(0, 0, 0, 0.88);
    z-index: 9999;
    align-items: center;
    justify-content: center;
    padding: 20px;
    cursor: zoom-out;
    text-shadow: none;
  }}
  .lightbox.open {{ display: flex; }}
  .lightbox img {{ max-width: 96vw; max-height: 94vh; background: #fff; border-radius: 3px; }}
  @media (max-width: 640px) {{
    .kpi-grid {{ grid-template-columns: repeat(2, 1fr); }}
  }}
  @media print {{
    body {{ background: #fff; padding: 0; text-shadow: none; }}
    .print-btn, .lightbox {{ display: none !important; }}
    figure {{ break-inside: avoid; border-color: #ccc; }}
    table {{ break-inside: avoid; }}
  }}
</style>
</head>
<body>
<div class="page">

  <div class="title-block">
    <h1>Microbiome Compositional Forensics Report</h1>
    <div class="meta-line">Mojtaba Rahmati &lt;mojtaba.rahmati.2001@gmail.com&gt;</div>
    <div class="meta-line">Repository: <code>{html.escape(km['project'])}</code> &middot; Generated: <code>{html.escape(km['generated_at_utc'])}</code> &middot; Raw manifest: <code>{km['manifest_total_bytes']}</code> bytes</div>
    <div class="meta-line">Cohorts: Baxter GLNE007 (PMID <code>27056827</code>) &middot; Davis/Proctor Oral 16S (PMID <code>30558773</code>, <code>29445129</code>) &middot; Karstens Mock (PMID <code>31164453</code>)</div>
    <div class="meta-line">Dual Runtime: Python <code>{html.escape(km['python_version'])}</code> (Windows) + R <code>{html.escape(km['r_version'])}</code> (WSL2 <code>microbiome-r</code>) &middot; Peak RSS: <code>{km['peak_rss_gib']:.4f} GiB</code></div>
    <button class="print-btn" onclick="window.print()">Print / Save PDF</button>
  </div>

  <p><strong>Summary.</strong> This study audits four recurring statistical traps in 16S rRNA microbiome analysis across three open-access benchmark cohorts (<code>{km['manifest_total_files']}</code> checksum-locked files, <code>{km['manifest_total_bytes'] / (1024*1024):.2f} MiB</code>). In Baxter GLNE007 (<code>N = {a['n_unique_patients']}</code> patients, <code>n = {a['n_complete_covariates']}</code> complete cases), recruitment site strongly confounds diagnosis (Cramer's <code>V = {a['site_dx_cramers_v']:.4f}</code>, <code>p = {fmt_p(a['site_dx_p'])}</code>), causing raw Bray-Curtis <code>PERMANOVA</code> significance for diagnosis to shift from <code>p = {fmt_p(s2['bray_curtis_raw_unadj_dx']['p'])}</code> to <code>p = {fmt_p(s2['bray_curtis_raw_adj_dx']['p'])}</code> after marginal adjustment, while <code>betadisper</code> shows higher dispersion in cancer (<code>p = {fmt_p(s2['bray_curtis_raw_betadisper']['dx_p'])}</code>). Under a <code>Site</code>-stratified permutation null (<code>B = 20</code>), unscreened <code>ANCOM-BC2</code> produced a median of <code>5</code> false discoveries (<code>mean FPR = 0.1322</code>), which collapsed to <code>0</code> when applying the pseudo-count sensitivity gate (<code>passed_ss</code>); similarly, all <code>7</code> adenoma hits failed <code>passed_ss</code> (<code>7 &rarr; 0</code>). Across <code>P1</code>-<code>P5</code> perturbations, <code>{vc.get('ROBUST', 0)}/18</code> candidate CRC genera remained <code>ROBUST</code> (<code>Peptostreptococcus</code>, <code>Porphyromonas</code>, <code>Parvimonas</code>, and <code>Fusobacterium</code>), whereas <code>{vc.get('ARTIFACT_OR_CONFOUNDED', 0)}/18</code> were classified <code>ARTIFACT_OR_CONFOUNDED</code>. In reagent-contamination benchmarks, pooled <code>decontam</code> removed <code>12.79%</code> to <code>15.76%</code> of Salter-listed reads with <code>0/82</code> HOMD false positives in oral samples, and preserved <code>9/9</code> mock ASVs in dilution titrations where naive blank subtraction removed <code>3/9</code> true taxa via cross-talk.</p>

  <div class="kpi-grid">
    <div class="kpi"><div class="val"><code>{a['n_complete_covariates']}/{a['n_samples']}</code></div><div class="lbl">Baxter Complete Cases</div></div>
    <div class="kpi"><div class="val"><code>{a['site_dx_cramers_v']:.3f}</code></div><div class="lbl">Site &times; dx Cramer's V</div></div>
    <div class="kpi"><div class="val"><code>5 &rarr; 0</code></div><div class="lbl">ANCOM-BC2 Null Med FP (<code>passed_ss</code>)</div></div>
    <div class="kpi"><div class="val"><code>{vc.get('ROBUST', 0)}/18</code></div><div class="lbl">ROBUST CRC Genera</div></div>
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
  <p>All <code>{km['manifest_total_files']}</code> raw inputs were fetched directly from primary author repositories and verified against exact byte lengths and <code>SHA-256</code> digests in <code>data/raw/manifest_sha256.json</code>. Pre-modeling checks (<code>bio-metadata-forensics v3.0</code>) flagged zero blockers (<code>BLOCKER = {km['stage1_severity_counts']['BLOCKER']}</code>, <code>MAJOR = {km['stage1_severity_counts']['MAJOR']}</code>, <code>MINOR = {km['stage1_severity_counts']['MINOR']}</code>) and identified four concrete input hazards before modeling began:</p>
  <div class="alert">
    <strong>Pre-modeling pitfalls caught before statistics ran:</strong>
    <ul>
      <li><strong>Classic Mac line endings:</strong> Baxter <code>metadata.tsv</code> uses bare <code>\\r</code> separators (<code>490</code> CR, <code>0</code> LF), normalized deterministically via <code>read_tsv_universal_newlines()</code>.</li>
      <li><strong>Trailing-tab mothur columns:</strong> Both Baxter <code>.shared</code> files ended with an all-<code>NaN</code> trailing column, explicitly stripped before integer validation.</li>
      <li><strong>Sentinel zero anthropometrics:</strong> Patient <code>2495653</code> (adenoma, U Michigan) carried <code>Height = 0.0</code>, <code>Weight = 0.0</code>, and <code>BMI = 0.0</code>; patient <code>2611670</code> (cancer, U Michigan) had missing <code>BMI</code>. Both were coerced to <code>NaN</code>, yielding <code>n = {a['n_complete_covariates']}</code> complete cases.</li>
      <li><strong>Excel coercion &amp; pooling traps in Cohort B:</strong> <code>davis_oral_metadata.tsv</code> contained <code>1</code> Excel <code>#NAME?</code> value in <code>Replicate</code>, <code>21</code> <code>R04</code> PCR barcode replicates, and the known double-pooled outlier <code>P1104C08703R00</code>. Excluding these plus <code>tube</code> extractions yielded <code>n = {b['n_plate_r00_clean']}</code> clean <code>plate + R00</code> libraries (<code>{b['n_true_samples']}</code> biological, <code>{b['n_controls']}</code> blanks, <code>{b['n_plates']}</code> plates).</li>
    </ul>
  </div>
  <p>In Cohort A, collapsing <code>{a['n_raw_otus']:,}</code> raw OTUs into <code>{a['n_genera_total']}</code> genus-level features (<code>{a['n_genera_prev10']}</code> at <code>&ge; 10%</code> prevalence; <code>{a['n_nonzero_sub_taxa']}</code> non-zero in the author subsample) conserved 100% of <code>{a['total_reads']:,}</code> reads with zero unmapped OTUs. The core design matrix (<code>dx + Site + Age + Gender + BMI</code>) was full rank (<code>{a['design_rank']}</code>) with max <code>VIF = {a['max_vif']:.3f}</code>. However, recruitment center was strongly associated with diagnosis (<code>V = {a['site_dx_cramers_v']:.4f}</code>, <code>p = {fmt_p(a['site_dx_p'])}</code>), alongside age (<code>p = {fmt_p(a['age_dx_p'])}</code>), sex (<code>V = {a['gender_dx_v']:.4f}</code>, <code>p = {fmt_p(a['gender_dx_p'])}</code>), and BMI (<code>p = {fmt_p(a['bmi_dx_p'])}</code>).</p>

  <figure>
    <img src="figures/fig01_metadata_and_site_confounding.png" alt="Metadata and Site confounding diagnostics in Baxter GLNE007" onclick="openLightbox(this)">
    <figcaption><strong>Figure 1.</strong> Cohort A (Baxter GLNE007, <code>n = 490</code>) pre-modeling diagnostics: (A) recruitment imbalance across four clinical centers, (B) log10 library depth by site (Kruskal <code>p = 0.364</code>, min <code>10,530</code> reads), and (C) variance explained (<code>R&sup2;</code>) on Aitchison PCA axes 1 and 2, showing stronger associations with <code>Site</code> and sequencing depth than with <code>dx</code>.</figcaption>
  </figure>

  <h2 id="sec2">2. Beta-Diversity: Site Confounding vs. Dispersion Heterogeneity (H2)</h2>
  <p>We evaluated <code>vegan::adonis2</code> (<code>{s2['permutations']}</code> permutations) across five distance matrices on the identical <code>n = {a['n_complete_covariates']}</code> complete-case set, pairing unadjusted <code>~ dx</code> models with marginal covariate-adjusted <code>~ dx + Site + Age + Gender + BMI</code> models and <code>vegan::betadisper</code> homogeneity tests.</p>
  <div class="table-wrap">
    <table>
      <thead><tr><th>Distance</th><th>Model</th><th>Term</th><th class="num">R&sup2;</th><th class="num">F</th><th class="num">p-value</th></tr></thead>
      <tbody>{''.join(perm_rows)}</tbody>
    </table>
  </div>
  <div class="table-wrap">
    <table>
      <thead><tr><th>Distance</th><th class="num">dx Disp. F</th><th class="num">dx Disp. p</th><th class="num">Normal</th><th class="num">Adenoma</th><th class="num">Cancer</th><th class="num">Site Disp. p</th></tr></thead>
      <tbody>{''.join(disp_rows)}</tbody>
    </table>
  </div>
  <p>On raw <code>Bray-Curtis</code>, unadjusted diagnosis reached marginal significance (<code>R&sup2; = {s2['bray_curtis_raw_unadj_dx']['R2']:.4f}</code>, <code>p = {fmt_p(s2['bray_curtis_raw_unadj_dx']['p'])}</code>), but marginal adjustment attenuated it past 0.05 (<code>R&sup2; = {s2['bray_curtis_raw_adj_dx']['R2']:.4f}</code>, <code>p = {fmt_p(s2['bray_curtis_raw_adj_dx']['p'])}</code>), while <code>Site</code> explained more variance (<code>R&sup2; = {s2['bray_curtis_raw_adj_site']['R2']:.4f}</code>, <code>p = {fmt_p(s2['bray_curtis_raw_adj_site']['p'])}</code>). Crucially, <code>betadisper</code> detected elevated dispersion in cancer on both <code>Aitchison_Genus</code> (<code>F = {s2['aitchison_genus_betadisper']['dx_F']:.3f}</code>, <code>p = {fmt_p(s2['aitchison_genus_betadisper']['dx_p'])}</code>) and <code>BrayCurtis_Genus_Raw</code> (<code>F = {s2['bray_curtis_raw_betadisper']['dx_F']:.3f}</code>, <code>p = {fmt_p(s2['bray_curtis_raw_betadisper']['dx_p'])}</code>), consistent with the Anna Karenina principle (Zaneveld et al., 2017). Among genus-level distances, only binary <code>Jaccard_Genus_Raw</code> combined adjusted significance (<code>p = {fmt_p(s2['jaccard_genus_adj_dx']['p'])}</code>) with homogeneous dispersion (<code>p = {fmt_p(s2['jaccard_genus_betadisper']['dx_p'])}</code>); at finer OTU resolution, <code>Aitchison_OTU_Sensitivity</code> likewise retained adjusted significance (<code>p = {fmt_p(s2['aitchison_otu_adj_dx']['p'])}</code>) with non-significant dispersion (<code>p = {fmt_p(s2['aitchison_otu_betadisper']['dx_p'])}</code>).</p>

  <figure>
    <img src="figures/fig02_permanova_vs_betadisper.png" alt="PERMANOVA versus betadisper comparison across five distance matrices" onclick="openLightbox(this)">
    <figcaption><strong>Figure 2.</strong> Stage 2 beta-diversity audit (<code>n = 488</code>, <code>999</code> permutations): (A) unadjusted <code>dx</code> vs. marginal adjusted <code>dx</code> and <code>Site</code> <code>R&sup2;</code>, (B) Bray-Curtis distance-to-centroid distributions showing higher variance in cancer, and (C) Aitchison genus PCA with group centroids and 95% ellipses.</figcaption>
  </figure>

  <h2 id="sec3">3. Compositional Differential Abundance and Null Calibration (H1)</h2>
  <p>Six differential abundance workflows were evaluated on the exact same universe of <code>{a['n_genera_prev10']}</code> genera (<code>&ge; 10%</code> prevalence). Pairwise Jaccard overlap across cancer-vs-normal calls ranged from <code>0.3571</code> to <code>0.7000</code>, reflecting sensitivity to normalization and covariate handling (Nearing et al., 2022).</p>
  <div class="table-wrap">
    <table>
      <thead><tr><th>Contrast</th><th>Method</th><th class="num">Nominal Hits (&alpha;=0.05)</th><th class="num">BH Hits (&alpha;=0.05)</th><th class="num">passed_ss</th></tr></thead>
      <tbody>{''.join(da_rows)}</tbody>
    </table>
  </div>
  <h3>Site-Stratified Permutation Null Calibration</h3>
  <p>Diagnosis labels were shuffled strictly inside each clinical center to preserve <code>Site &times; dx</code> recruitment counts. Without the pseudo-count sensitivity filter, <code>ANCOM-BC2</code> produced inflated false discoveries under the null (median <code>5</code>, mean <code>4.60</code>, max <code>10</code>, empirical FPR <code>0.1322</code> at nominal <code>p &lt; 0.05</code>). Enforcing <code>passed_ss == TRUE</code> reduced median null false discoveries to <code>0</code> (mean <code>{km['stage3_da_and_nulls']['ancombc2_passed_ss_null_mean']:.2f}</code>, max <code>{km['stage3_da_and_nulls']['ancombc2_passed_ss_null_max']}</code>; <code>7/20 = 35%</code> of null runs retained 1-2 hits, vs. <code>0/20</code> for <code>ALDEx2</code> and <code>0/50</code> for <code>CLR_OLS_Adjusted</code>), consistent with Lin and Peddada (2024). The same filter eliminated all <code>7</code> unconfirmed adenoma hits (<code>7 &rarr; 0</code>). Two null-loop caveats apply: (1) for runtime, the heavy null loop ran <code>ANCOM-BC2</code> with <code>struc_zero = FALSE</code> and <code>ALDEx2</code> with <code>mc.samples = 64</code> (vs. <code>128</code> observed), and (2) <code>Rarefied_Wilcoxon</code> pads <code>28/115</code> absent author-subsampled genera with zeros (<code>p = 1.0</code>), so its active-universe FPR across the <code>87</code> non-zero genera is <code>{km['stage3_da_and_nulls']['rarefied_wilcoxon_active87_fpr']:.4f}</code> rather than <code>0.0400</code>.</p>
  <div class="table-wrap">
    <table>
      <thead><tr><th>Method</th><th class="num">B</th><th class="num">Med Hits</th><th class="num">Mean Hits</th><th class="num">Max Hits</th><th class="num">Med Hits (ss)</th><th class="num">Mean FPR (p&lt;0.05)</th></tr></thead>
      <tbody>{''.join(null_rows)}</tbody>
    </table>
  </div>

  <figure>
    <img src="figures/fig03_compositional_da_and_nulls.png" alt="Cross-method DA comparison, Jaccard heatmap, and Site-stratified null calibration" onclick="openLightbox(this)">
    <figcaption><strong>Figure 3.</strong> Stage 3 differential abundance benchmark (<code>115</code> genera, <code>n = 488</code>): (A) significant discoveries highlighting <code>ANCOM-BC2</code> filtering by <code>passed_ss</code> (<code>8 &rarr; 5</code> cancer, <code>7 &rarr; 0</code> adenoma), (B) pairwise Jaccard overlap for cancer vs. normal, and (C) <code>Site</code>-stratified permutation null FPR calibration.</figcaption>
  </figure>

  <h2 id="sec4">4. Kitome and Low-Biomass Decontamination Benchmarks (H3)</h2>
  <p>Because Baxter GLNE007 contains no extraction blanks, contaminant removal was benchmarked independently on Cohort B (Davis/Proctor oral 16S: <code>{b['n_true_samples']}</code> biological samples, <code>{b['n_controls']}</code> blanks, <code>{b['n_salter_only_asvs']}</code> Salter-only ASVs, <code>{b['n_homd_only_asvs']}</code> HOMD-only ASVs) and Cohort C (Karstens ZymoBIOMICS mock dilution <code>D0</code>-<code>D8</code> plus blank, <code>{c['n_taxa_evaluated']}</code> ASVs evaluated against <code>{c['n_exact_mock_asvs']}</code> exact mock ASVs).</p>
  <div class="table-wrap">
    <table>
      <thead><tr><th>Oral 16S Mode</th><th class="num">TP (Salter)</th><th class="num">FP (HOMD)</th><th class="num">Sensitivity</th><th class="num">Specificity</th><th class="num">Salter Reads Rm</th><th class="num">HOMD Reads Rm</th></tr></thead>
      <tbody>{''.join(oral_rows)}</tbody>
    </table>
  </div>
  <div class="table-wrap">
    <table>
      <thead><tr><th>Mock Dilution Strategy</th><th class="num">TP (Contam)</th><th class="num">FP (Mock)</th><th class="num">Precision</th><th class="num">Recall</th><th class="num">F1</th><th class="num">Mock Spec.</th></tr></thead>
      <tbody>{''.join(mock_rows)}</tbody>
    </table>
  </div>
  <p>In Cohort B, all pooled <code>decontam</code> modes preserved <code>82/82</code> HOMD resident ASVs (<code>Specificity = 1.0000</code>) while removing <code>12.79%</code> to <code>15.76%</code> of Salter-listed reads; plate-batched combined mode flagged only <code>1</code> HOMD ASV (<code>0.01%</code> of HOMD reads). In Cohort C, the 8 bacterial species in the ZymoBIOMICS mock map to <code>9</code> exact V4 ASVs (including intragenomic <em>Enterobacteriaceae</em> copy variant <code>ASV_8</code>, accounting for <code>99.95%</code> of <code>D0</code> reads vs. <code>96.82%</code> by genus name alone). Mock share dropped from <code>99.95%</code> at <code>D0</code> (<code>138.8 ng/&micro;L</code>) to <code>19.94%</code> at <code>D8</code> (<code>13.8 ng/&micro;L</code>) and <code>1.17%</code> in the blank (<code>10.5 ng/&micro;L</code>). Across thresholds <code>0.1</code> to <code>0.5</code>, <code>decontam</code> removed <code>0/9</code> true mock ASVs (<code>Specificity = 1.0000</code>, low recall <code>0.0363</code> to <code>0.2625</code> at <code>n = 9</code>). Although <code>naive_relabund_1pct</code> reached <code>F1 = 0.9898</code> on this equimolar mock (where true species start at ~10-15%), a 1% cutoff would discard rare clinical pathogens such as <code>Fusobacterium</code> or <code>Parvimonas</code>. Conversely, naive blank subtraction removed <code>3/9</code> true mock ASVs (<code>Specificity = 0.6667</code>) because cross-talk placed mock sequences inside the extraction blank.</p>

  <figure>
    <img src="figures/fig04_decontam_kitome_benchmark.png" alt="Kitome decontamination benchmarks on oral 16S and mock dilution cohorts" onclick="openLightbox(this)">
    <figcaption><strong>Figure 4.</strong> Stage 4 decontamination benchmarks: (A) Cohort B oral 16S (<code>n = 569</code>, <code>30</code> blanks) Salter TP vs. HOMD FP, (B) Cohort C dilution titration from <code>D0</code> to <code>D8</code> and blank, and (C) Cohort C mock specificity vs. contaminant recall showing naive blank-subtraction damage.</figcaption>
  </figure>

  <h2 id="sec5">5. Counterfactual Perturbations and Four-Tier Verdicts (H4)</h2>
  <p>All <code>18</code> union cancer-vs-normal genera (<code>FDR &lt; 0.05</code> in at least one method) were stress-tested across five perturbation families (<code>P1</code>-<code>P5</code>): unadjusted vs. 4-fold leave-one-site-out (<code>LOSO</code>) CLR OLS and <code>ANCOM-BC2</code>, excluding antibiotic users (<code>n = 5</code>) and low-complexity runs (<code>n = 13</code>), retaining all <code>n = 490</code> patients without <code>BMI</code>, restricting controls to <code>Normal</code> (excluding <code>50</code> <code>High Risk Normal</code>; note <code>0</code> genera differed between <code>High Risk Normal</code> and <code>Normal</code> at <code>FDR &lt; 0.05</code>), fitting a 5-tier ordinal clinical trend, varying prevalence cutoffs (<code>5%</code> and <code>20%</code>), and testing raw OTU-level concordance.</p>
  <div class="table-wrap">
    <table>
      <thead><tr><th>ID</th><th>Headline Hypothesis</th><th>Verdict</th><th>Evidence Summary</th></tr></thead>
      <tbody>{''.join(hyp_rows)}</tbody>
    </table>
  </div>
  <div class="table-wrap">
    <table>
      <thead><tr><th>Taxon</th><th class="num">ABC2 LFC</th><th class="num">q-value</th><th class="num">passed_ss</th><th class="num">Methods</th><th class="num">CLR Perts</th><th class="num">LOSO</th><th class="num">OTU Rep</th><th>Verdict</th></tr></thead>
      <tbody>{''.join(verdict_rows)}</tbody>
    </table>
  </div>
  <p>Exactly <code>{vc.get('ROBUST', 0)}/18</code> genera satisfied every criterion for <code>ROBUST</code>: <code>Peptostreptococcus</code>, <code>Porphyromonas</code>, <code>Parvimonas</code>, and <code>Fusobacterium</code>. Two genera were labeled <code>CONTEXT_OR_PROXY_DEPENDENT</code> due to single-site LOSO loss of significance (<code>Betaproteobacteria_unclassified</code> on <code>-DF</code>; <code>Anaerococcus</code> on <code>-MDA</code>), <code>{vc.get('FRAGILE', 0)}/18</code> were labeled <code>FRAGILE</code> (consistent across 4/4 CLR LOSO folds but missing strict multi-method consensus, including <code>Pasteurellaceae_unclassified</code>), and <code>{vc.get('ARTIFACT_OR_CONFOUNDED', 0)}/18</code> were labeled <code>ARTIFACT_OR_CONFOUNDED</code> (including the three <code>ANCOM-BC2</code> pseudo-count failures: <code>Succiniclasticum</code>, <code>Alloprevotella</code>, and <code>Sutterella</code>).</p>

  <figure>
    <img src="figures/fig05_perturbation_verdict_matrix.png" alt="Perturbation stability heatmap and four-tier verdicts for 18 union CRC genera" onclick="openLightbox(this)">
    <figcaption><strong>Figure 5.</strong> Stage 5 counterfactual perturbation matrix across <code>18</code> union CRC candidate genera: (A) stability across <code>P1</code>-<code>P5</code> checks, <code>ANCOM-BC2 passed_ss</code>, and raw OTU-level replication, and (B) strict four-tier verdict counts.</figcaption>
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
    <li>Baxter NT, Ruffin MT 4th, Rogers MAM, Schloss PD. <em>Genome Medicine</em> 2016; 8:37 (<code>PMID 27056827</code>, <code>DOI 10.1186/s13073-016-0290-3</code>).</li>
    <li>Davis NM, Proctor DM, Holmes SP, Relman DA, Callahan BJ. <em>Microbiome</em> 2018; 6:226 (<code>PMID 30558773</code>, <code>DOI 10.1186/s40168-018-0605-2</code>).</li>
    <li>Proctor DM et al. <em>Nature Communications</em> 2018; 9:681 (<code>PMID 29445129</code>, <code>DOI 10.1038/s41467-018-02900-1</code>).</li>
    <li>Karstens L et al. <em>mSystems</em> 2019; 4(4):e00290-19 (<code>PMID 31164453</code>, <code>DOI 10.1128/mSystems.00290-19</code>).</li>
    <li>Lin H, Peddada SD. <em>Nature Methods</em> 2024; 21:83-91 (<code>PMID 38158428</code>, <code>DOI 10.1038/s41592-023-02092-7</code>).</li>
    <li>Nearing JT et al. <em>Nature Communications</em> 2022; 13:342 (<code>PMID 35039521</code>, <code>DOI 10.1038/s41467-022-28034-z</code>).</li>
    <li>Gloor GB et al. <em>Frontiers in Microbiology</em> 2017; 8:2224 (<code>PMID 29187837</code>, <code>DOI 10.3389/fmicb.2017.02224</code>).</li>
    <li>Salter SJ et al. <em>BMC Biology</em> 2014; 12:87 (<code>PMID 25387460</code>, <code>DOI 10.1186/s12915-014-0087-z</code>).</li>
    <li>McMurdie PJ, Holmes S. <em>PLoS Computational Biology</em> 2014; 10(4):e1003531 (<code>PMID 24699258</code>, <code>DOI 10.1371/journal.pcbi.1003531</code>).</li>
    <li>Schloss PD. <em>mSphere</em> 2024; 9(2):e00354-23 (<code>PMID 38251877</code>, <code>DOI 10.1128/msphere.00354-23</code>).</li>
    <li>Anderson MJ, Walsh DCI. <em>Ecological Monographs</em> 2013; 83(4):557-574 (<code>DOI 10.1890/12-2010.1</code>).</li>
    <li>Zaneveld JR, McMinds R, Vega Thurber R. <em>Nature Microbiology</em> 2017; 2:17121 (<code>PMID 28836573</code>, <code>DOI 10.1038/nmicrobiol.2017.121</code>).</li>
  </ul>

</div>

<div class="lightbox" id="lightbox" onclick="closeLightbox()">
  <img id="lightbox-img" src="" alt="Expanded figure">
</div>
<script>
function openLightbox(el) {{
  document.getElementById('lightbox-img').src = el.src;
  document.getElementById('lightbox').classList.add('open');
}}
function closeLightbox() {{
  document.getElementById('lightbox').classList.remove('open');
}}
document.addEventListener('keydown', function(e) {{
  if (e.key === 'Escape') closeLightbox();
}});
</script>
</body>
</html>
"""
    OUT_HTML.write_text(doc, encoding="utf-8")
    print(f"[OK] Wrote {OUT_HTML} ({len(doc):,} chars)")


def main() -> int:
    km = build_key_metrics()
    render_html(km)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
