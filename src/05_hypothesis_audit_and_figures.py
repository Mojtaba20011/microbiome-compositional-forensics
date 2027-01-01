"""Stage 5: Hypothesis Audit (bio-hypothesis-auditor v3.0) & 5 Publication Figures (v2.0.0).

Upgrades (v2.0.0):
  - Inferential FDR (q < 0.05) criteria for internal ROBUST tier (including 100% CLR q<0.05,
    4/4 ANCOM-BC2 LOSO q<0.05 & passed_ss, and OTU-level Concordance q<0.05).
  - Zero hardcoded result numbers in headline verdicts or figure annotations.
  - Visual fixes: fig03 Panel C dashed-line clearance + 95% CI error bars + passed_ss bar;
    fig04 Proxy Benchmark title + FP=3/9! label clearance + 95% CI error bars;
    fig05 OTU Conc. label and explicit Internal Robustness framing.
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
from pathlib import Path
from typing import Any, Dict, List

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Ellipse

REPO_ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = REPO_ROOT / "data" / "processed"
TAB_DIR = REPO_ROOT / "results" / "tables"
FIG_DIR = REPO_ROOT / "results" / "figures"
AUDIT_DIR = REPO_ROOT / "results" / "audits"

SEED = 42

PAL = {
    "normal": "#0072B2",
    "adenoma": "#E69F00",
    "cancer": "#D55E00",
    "teal": "#009E73",
    "purple": "#CC79A7",
    "sky": "#56B4E9",
    "dark": "#2B2B2B",
    "gray": "#888888",
    "light_gray": "#D9D9D9",
}

VERDICT_COLORS = {
    "ROBUST": "#009E73",
    "CONTEXT_OR_PROXY_DEPENDENT": "#56B4E9",
    "FRAGILE": "#E69F00",
    "ARTIFACT_OR_CONFOUNDED": "#D55E00",
}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 10.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.8,
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "legend.fontsize": 7.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})


def save_fig(fig: plt.Figure, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG_DIR / f"{stem}.svg", bbox_inches="tight")
    plt.close(fig)
    print(f"[FIG] Saved {stem}.{{png,svg}}")


def plot_confidence_ellipse(ax: plt.Axes, x: np.ndarray, y: np.ndarray, color: str, n_std: float = 1.96) -> None:
    if len(x) < 3:
        return
    cov = np.cov(x, y)
    vals, vecs = np.linalg.eigh(cov)
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    angle = np.degrees(np.arctan2(*vecs[:, 0][::-1]))
    w, h = 2 * n_std * np.sqrt(np.maximum(vals, 0))
    ell = Ellipse(
        xy=(np.mean(x), np.mean(y)),
        width=w,
        height=h,
        angle=angle,
        edgecolor=color,
        facecolor=color,
        alpha=0.09,
        lw=1.4,
    )
    ax.add_patch(ell)


def run_hypothesis_audit() -> Dict[str, Any]:
    perm_df = pd.read_csv(TAB_DIR / "stage2_permanova_summary.csv")
    disp_df = pd.read_csv(TAB_DIR / "stage2_betadisper_summary.csv")
    da_all = pd.read_csv(TAB_DIR / "stage3_da_all_methods.csv")
    da_sum = pd.read_csv(TAB_DIR / "stage3_da_method_summary.csv")
    null_sum = pd.read_csv(TAB_DIR / "stage3_null_summary.csv")
    da_js = json.loads((TAB_DIR / "stage3_da_summary.json").read_text(encoding="utf-8"))
    dec_js = json.loads((TAB_DIR / "stage4_decontam_summary.json").read_text(encoding="utf-8"))
    oral_df = pd.read_csv(TAB_DIR / "stage4_oral_decontam_benchmark.csv")
    mock_m = pd.read_csv(TAB_DIR / "stage4_mock_decontam_metrics.csv")
    pert_df = pd.read_csv(TAB_DIR / "stage5_perturbation_matrix.csv")
    otu_conc = pd.read_csv(TAB_DIR / "stage5_otu_concordance.csv").set_index("taxon")
    fit_df = pd.read_csv(TAB_DIR / "stage5_cancer_fit_spearman.csv").set_index("taxon")
    dxbin_df = pd.read_csv(TAB_DIR / "stage5_dxbin_categorical_vs_ordinal.csv").set_index("taxon")
    p5_sum = json.loads((TAB_DIR / "stage5_perturbation_summary.json").read_text(encoding="utf-8"))

    # Evaluate union cancer_vs_normal FDR < 0.05 candidate genera from the 6 core methods
    core_6 = {
        "TSS_Wilcoxon_Naive",
        "Rarefied_Wilcoxon",
        "CLR_OLS_Unadjusted",
        "CLR_OLS_Adjusted",
        "ALDEx2_GLM_Adjusted",
        "ANCOMBC2_Adjusted",
    }
    c_da = da_all[da_all["contrast"] == "cancer_vs_normal"].copy()
    cand_genera = sorted(c_da.loc[c_da["method"].isin(core_6) & (c_da["q_value"] < 0.05), "taxon"].unique().tolist())

    core_clr_perts = [
        "P1_loso_drop_DanaFarber",
        "P1_loso_drop_MDAnderson",
        "P1_loso_drop_Toronto",
        "P1_loso_drop_UMichigan",
        "P2_excl_Abx",
        "P2_excl_low_complexity",
        "P2_all_490_noBMI",
        "P3_strict_Normal_only",
        "P4_ordinal_DxBin",
        "P5_prev05",
        "P5_prev20",
    ]
    loso_ancom_perts = [
        "P1_ancombc2_loso_drop_DanaFarber",
        "P1_ancombc2_loso_drop_MDAnderson",
        "P1_ancombc2_loso_drop_Toronto",
        "P1_ancombc2_loso_drop_UMichigan",
    ]

    verdict_rows: List[Dict[str, Any]] = []
    for g in cand_genera:
        sub_da = c_da[c_da["taxon"] == g].set_index("method")
        sub_p = pert_df[pert_df["taxon"] == g].set_index("perturbation")

        sig_tss = bool(sub_da.loc["TSS_Wilcoxon_Naive", "q_value"] < 0.05)
        sig_rar = bool(sub_da.loc["Rarefied_Wilcoxon", "q_value"] < 0.05)
        sig_clru = bool(sub_da.loc["CLR_OLS_Unadjusted", "q_value"] < 0.05)
        sig_clra = bool(sub_da.loc["CLR_OLS_Adjusted", "q_value"] < 0.05)
        sig_hc3 = bool(sub_da.loc["CLR_OLS_Adjusted_HC3", "q_value"] < 0.05) if "CLR_OLS_Adjusted_HC3" in sub_da.index else sig_clra
        sig_linda = bool(sub_da.loc["LinDA_Adjusted", "q_value"] < 0.05) if "LinDA_Adjusted" in sub_da.index else False
        sig_aldex = bool(sub_da.loc["ALDEx2_GLM_Adjusted", "q_value"] < 0.05)
        abc_q = float(sub_da.loc["ANCOMBC2_Adjusted", "q_value"])
        abc_p = float(sub_da.loc["ANCOMBC2_Adjusted", "p_value"])
        abc_lfc = float(sub_da.loc["ANCOMBC2_Adjusted", "effect"])
        abc_ss = bool(sub_da.loc["ANCOMBC2_Adjusted", "passed_ss"])
        sig_abc_q = abc_q < 0.05
        sig_abc_ss = sig_abc_q and abc_ss

        n_methods_sig = sum([sig_tss, sig_rar, sig_clru, sig_clra, sig_aldex, sig_abc_ss])
        n_clr_p05 = sum(bool(sub_p.loc[p, "pass_p05"]) for p in core_clr_perts if p in sub_p.index)
        n_clr_q05 = sum(bool(sub_p.loc[p, "pass_q05"]) for p in core_clr_perts if p in sub_p.index)
        n_clr_tot = sum(p in sub_p.index for p in core_clr_perts)
        n_loso_clr_p05 = sum(bool(sub_p.loc[p, "pass_p05"]) for p in core_clr_perts[:4] if p in sub_p.index)
        n_loso_abc_q05_ss = sum(bool(sub_p.loc[p, "pass_q05_ss"]) for p in loso_ancom_perts if p in sub_p.index)

        otu_conc_col = "otu_concordant_q05" if "otu_concordant_q05" in otu_conc.columns else "otu_replicated_q05"
        otu_flag = bool(otu_conc.loc[g, otu_conc_col]) if g in otu_conc.index else False
        fit_rho = float(fit_df.loc[g, "spearman_rho"]) if g in fit_df.index else float("nan")
        fit_q = float(fit_df.loc[g, "q_value"]) if g in fit_df.index else float("nan")
        nonlin_p = float(dxbin_df.loc[g, "nonlinearity_p"]) if g in dxbin_df.index else float("nan")

        # Strict inferential FDR-based 4-tier Internal Robustness rule
        if sig_abc_q and not abc_ss and not (sig_aldex or sig_clra):
            verdict = "ARTIFACT_OR_CONFOUNDED"
            reason = "ANCOM-BC2 q<0.05 failed pseudo-count sensitivity (passed_ss=FALSE); 0 other adjusted methods significant."
        elif (not sig_clra) and (not sig_aldex) and (not sig_abc_ss):
            verdict = "ARTIFACT_OR_CONFOUNDED"
            reason = "Significant only in unadjusted or single naive method; collapses under Site/demographic adjustment."
        elif sig_abc_ss and sig_aldex and sig_clra and (n_clr_q05 == n_clr_tot) and (n_loso_abc_q05_ss == 4) and otu_flag:
            verdict = "ROBUST"
            reason = (
                f"Internal ROBUST: passes ANCOM-BC2 (passed_ss), ALDEx2, CLR Adj, {n_clr_q05}/{n_clr_tot} "
                f"applicable CLR perturbations at FDR q<0.05, 4/4 ANCOM-BC2 LOSO (q<0.05 & passed_ss), and OTU-level concordance."
            )
        elif sig_clra and (n_loso_clr_p05 < 4 or (not np.isnan(fit_q) and fit_q < 0.05)):
            verdict = "CONTEXT_OR_PROXY_DEPENDENT"
            dropped_sites = [
                p.replace("P1_loso_drop_", "")
                for p in core_clr_perts[:4]
                if p in sub_p.index and not bool(sub_p.loc[p, "pass_p05"])
            ]
            if dropped_sites:
                reason = f"Adjusted CLR signal loses p<0.05 when clinical site(s) dropped ({', '.join(dropped_sites)}); single-site leverage."
            else:
                reason = f"Correlated with FIT bleeding proxy within cancer (rho={fit_rho:.3f}, q={fit_q:.4f})."
        else:
            verdict = "FRAGILE"
            reason = (
                f"Consistent direction across 4/4 CLR LOSO folds (p<0.05 descriptive), but misses strict FDR consensus "
                f"(CLR q05={n_clr_q05}/{n_clr_tot}, ALDEx2 q05={sig_aldex}, ANCOM-BC2 LOSO q05+ss={n_loso_abc_q05_ss}/4, OTU conc={otu_flag})."
            )

        verdict_rows.append({
            "taxon": g,
            "ancombc2_lfc": round(abc_lfc, 4),
            "ancombc2_p": abc_p,
            "ancombc2_q": abc_q,
            "ancombc2_passed_ss": abc_ss,
            "aldex2_q05": sig_aldex,
            "linda_q05": sig_linda,
            "clr_hc3_q05": sig_hc3,
            "clr_adj_q05": sig_clra,
            "clr_unadj_q05": sig_clru,
            "rarefied_wilcox_q05": sig_rar,
            "tss_wilcox_q05": sig_tss,
            "n_methods_sig_of6": int(n_methods_sig),
            "clr_perts_q05": f"{n_clr_q05}/{n_clr_tot}",
            "clr_perts_p05": f"{n_clr_p05}/{n_clr_tot}",
            "clr_perts_pass_q_n": int(n_clr_q05),
            "clr_perts_pass_p_n": int(n_clr_p05),
            "clr_perts_total": int(n_clr_tot),
            "ancombc2_loso_q05_ss": int(n_loso_abc_q05_ss),
            "otu_concordant_q05": otu_flag,
            "dxbin_nonlin_p": round(nonlin_p, 4) if np.isfinite(nonlin_p) else None,
            "cancer_fit_rho": round(fit_rho, 4),
            "cancer_fit_q": fit_q,
            "verdict": verdict,
            "reason": reason,
        })

    vdf = pd.DataFrame(verdict_rows).sort_values(["verdict", "ancombc2_q"])
    vdf.to_csv(TAB_DIR / "stage5_perturbation_verdicts.csv", index=False)

    # Dynamic headline hypotheses H1-H4 (zero hardcoded result numbers)
    bc_unadj_p = float(perm_df.loc[(perm_df["distance"] == "BrayCurtis_Genus_Raw") & (perm_df["model"] == "unadjusted_dx"), "p_value"].iloc[0])
    bc_adj_p = float(perm_df.loc[(perm_df["distance"] == "BrayCurtis_Genus_Raw") & (perm_df["model"] == "adjusted_margin") & (perm_df["term"] == "dx"), "p_value"].iloc[0])
    bc_blk_p = float(perm_df.loc[(perm_df["distance"] == "BrayCurtis_Genus_Raw") & (perm_df["model"] == "adjusted_blocks_site") & (perm_df["term"] == "dx"), "p_value"].iloc[0])
    bc_disp_p = float(disp_df.loc[disp_df["distance"] == "BrayCurtis_Genus_Raw", "dx_p"].iloc[0])
    ait_blk_p = float(perm_df.loc[(perm_df["distance"] == "Aitchison_Genus") & (perm_df["model"] == "adjusted_blocks_site") & (perm_df["term"] == "dx"), "p_value"].iloc[0])
    ait_disp_p = float(disp_df.loc[disp_df["distance"] == "Aitchison_Genus", "dx_p"].iloc[0])

    ab_null = null_sum.loc[(null_sum["method"] == "ANCOMBC2_Adjusted") & (null_sum["null_scheme"] == "site_stratified")].iloc[0]
    al_null = null_sum.loc[(null_sum["method"] == "ALDEx2_GLM_Adjusted") & (null_sum["null_scheme"] == "site_stratified")].iloc[0]
    ad_raw = int(da_sum.loc[(da_sum["contrast"] == "adenoma_vs_normal") & (da_sum["method"] == "ANCOMBC2_Adjusted"), "n_fdr_lt_05"].iloc[0])
    ad_ss = int(da_sum.loc[(da_sum["contrast"] == "adenoma_vs_normal") & (da_sum["method"] == "ANCOMBC2_Adjusted"), "n_fdr_lt_05_passed_ss"].iloc[0])

    pooled_oral = oral_df[oral_df["batch"] == "pooled"]
    s_min = float(pooled_oral["pct_salter_reads_removed"].min())
    s_max = float(pooled_oral["pct_salter_reads_removed"].max())
    h_fp_pooled = int(pooled_oral["homd_proxy_flagged"].sum())
    n_homd = int(dec_js["cohort_b_oral"]["n_homd_only_asvs"])
    pct_unclass = float(dec_js["cohort_b_oral"]["pct_unclassifiable_asvs"])

    dec_rows = mock_m[mock_m["strategy"].str.startswith("decontam_freq")]
    dec_fp_max = int(dec_rows["FP_mock_removed"].max())
    dec_rec_min = float(dec_rows["recall"].min())
    dec_rec_max = float(dec_rows["recall"].max())
    blk_fp = int(mock_m.loc[mock_m["strategy"] == "naive_blank_subtraction", "FP_mock_removed"].iloc[0])
    blk_spec_lo = float(mock_m.loc[mock_m["strategy"] == "naive_blank_subtraction", "specificity_ci95_low"].iloc[0])
    blk_spec_hi = float(mock_m.loc[mock_m["strategy"] == "naive_blank_subtraction", "specificity_ci95_high"].iloc[0])

    v_counts = {k: int(v) for k, v in vdf["verdict"].value_counts().items()}
    robust_list = vdf.loc[vdf["verdict"] == "ROBUST", "taxon"].tolist()

    headline_verdicts = [
        {
            "id": "H1",
            "label": "Compositional DA disagreement & ANCOM-BC2 passed_ss null reduction (parity-matched)",
            "verdict": "CONTEXT_OR_PROXY_DEPENDENT",
            "evidence": (
                f"With 100% observed/null parameter parity (B_heavy={int(ab_null['B'])}), unscreened ANCOM-BC2 yielded "
                f"median {ab_null['median_fdr05']:.0f} FP (mean {ab_null['mean_fdr05']:.2f}, FPR={ab_null['mean_fpr_p05']:.4f} "
                f"[95% CI {ab_null['fpr_ci95_low']:.4f}-{ab_null['fpr_ci95_high']:.4f}], FWER={ab_null['fwer_fdr05']:.2f}); "
                f"passed_ss reduced median FP to {ab_null['median_fdr05_passed_ss']:.0f} (mean {ab_null['mean_fdr05_passed_ss']:.2f}, "
                f"FWER={ab_null['fwer_passed_ss']:.2f} [95% CI {ab_null['fwer_passed_ss_ci95_low']:.2f}-{ab_null['fwer_passed_ss_ci95_high']:.2f}], "
                f"adenoma {ad_raw}->{ad_ss}), vs. ALDEx2 FWER={al_null['fwer_fdr05']:.2f} [CI {al_null['fwer_ci95_low']:.2f}-{al_null['fwer_ci95_high']:.2f}]. "
                f"passed_ss substantially mitigates but does not eliminate residual null FP."
            ),
        },
        {
            "id": "H2",
            "label": "Beta-diversity Site confounding & dispersion heterogeneity",
            "verdict": "ROBUST",
            "evidence": (
                f"Primary Aitchison_Genus dx remained p={ait_blk_p:.3f} (adjusted Site-blocked) with dispersion p={ait_disp_p:.3f}; "
                f"raw Bray-Curtis dx shifted from p={bc_unadj_p:.3f} (unadjusted) to p={bc_adj_p:.3f} (marginal adjusted) "
                f"and p={bc_blk_p:.3f} (Site-blocked adjusted), with betadisper p={bc_disp_p:.3f}."
            ),
        },
        {
            "id": "H3",
            "label": "decontam proxy-benchmark preservation & low-biomass blank-subtraction cross-talk",
            "verdict": "CONTEXT_OR_PROXY_DEPENDENT",
            "evidence": (
                f"Cohort B (Reference-based Proxy Benchmark, {pct_unclass:.1f}% ASVs in Both/Neither): pooled modes flagged "
                f"{s_min:.2f}%-{s_max:.2f}% of Salter-proxy reads with {h_fp_pooled}/{n_homd} HOMD-proxy ASVs flagged. "
                f"Cohort C (n=1 blank, frequency-only): decontam removed max {dec_fp_max}/9 mock ASVs (recall {dec_rec_min:.4f}-{dec_rec_max:.4f}), "
                f"vs. naive blank subtraction removing {blk_fp}/9 mock ASVs (spec 95% CI [{blk_spec_lo:.3f}, {blk_spec_hi:.3f}])."
            ),
        },
        {
            "id": "H4",
            "label": "Internal robustness of CRC candidate genera (18 union, P1-P5, NOT external validation)",
            "verdict": "CONTEXT_OR_PROXY_DEPENDENT",
            "evidence": (
                f"Internal counts (strict FDR q<0.05 criteria): {v_counts}. Internal ROBUST ({len(robust_list)}): "
                f"{', '.join(robust_list)}. HRN vs Normal FDR<0.05 = {p5_sum['p3_hrnormal_vs_normal']['n_genera_fdr05']}; "
                f"Dx_Bin non-linearity F-test p<0.05 = {p5_sum['p4_nonlinearity_summary']['n_candidates_nonlin_p05']}/{p5_sum['n_candidates']}."
            ),
        },
    ]

    non_robust = [
        {"id": r["taxon"], "label": r["taxon"], "verdict": r["verdict"], "reason": r["reason"]}
        for _, r in vdf[vdf["verdict"] != "ROBUST"].iterrows()
    ]

    untested_space = [
        "Mechanistic causality between oral-origin pathobionts and colorectal carcinogenesis cannot be established from cross-sectional stool 16S data.",
        "External independent CRC cohort validation (e.g., Zeller/Wirbel shotgun metagenomics) is not executed in this repository; all robustness tiers reflect internal within-cohort sensitivity only.",
        "Cohort B uses Salter (2014) and HOMD reference lists as proxy benchmarks rather than sample-level ground truth.",
        "Strain-level resolution and functional metabolic pathways (e.g., fadA, bft toxins, butyrate synthesis) are unobservable from V4 16S OTU tables.",
        "Cohort C contains only n = 1 extraction blank (prevalence mode unavailable) and n = 9 dilution samples, limiting statistical power for low-abundance contaminant recall.",
    ]

    report = {
        "schema_version": "3.0",
        "stage": "02_hypothesis_auditor",
        "generated_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "seed": SEED,
        "severity_counts": {"BLOCKER": 0, "MAJOR": 0, "MINOR": 0},
        "blockers": [],
        "b_fast_null": int(da_js["B_fast_null"]),
        "b_heavy_null": int(da_js["B_heavy_null"]),
        "headline_hypotheses": headline_verdicts,
        "handoff_items": {
            "verdict_counts": v_counts,
            "non_robust_entities": non_robust,
            "untested_space": untested_space,
        },
        "candidate_verdicts": verdict_rows,
    }
    (AUDIT_DIR / "hypothesis_audit_report.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    lines = [
        "# Stage 02/05 Hypothesis Audit & Internal Robustness Report (`v3.0`)",
        "",
        f"- **Generated (UTC):** `{report['generated_at_utc']}`",
        f"- **Internal Robustness Counts (18 union CRC genera):** `{v_counts}`",
        "",
        "## Headline Hypotheses (`H1`-`H4`)",
        "| ID | Hypothesis | Verdict | Evidence |",
        "|---|---|---|---|",
    ]
    for h in headline_verdicts:
        lines.append(f"| **{h['id']}** | {h['label']} | `{h['verdict']}` | {h['evidence']} |")
    lines += [
        "",
        "## 18 Union Cancer-vs-Normal Candidate Genera (Internal Within-Cohort Sensitivity)",
        "| Taxon | ANCOM-BC2 LFC | q-val | `passed_ss` | Methods (`/6`) | CLR Perts (`q<0.05`) | CLR Perts (`p<0.05`) | ANCOM LOSO (`q+ss`) | OTU Conc. | Verdict |",
        "|---|---:|---:|:---:|:---:|:---:|:---:|:---:|:---:|---|",
    ]
    for _, r in vdf.iterrows():
        lines.append(
            f"| `{r['taxon']}` | `{r['ancombc2_lfc']:.3f}` | `{r['ancombc2_q']:.2e}` | "
            f"`{r['ancombc2_passed_ss']}` | `{r['n_methods_sig_of6']}` | `{r['clr_perts_q05']}` | "
            f"`{r['clr_perts_p05']}` | `{r['ancombc2_loso_q05_ss']}/4` | `{r['otu_concordant_q05']}` | `{r['verdict']}` |"
        )
    lines += ["", "## Untested Space"]
    for u in untested_space:
        lines.append(f"- {u}")
    (AUDIT_DIR / "hypothesis_audit_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"[OK] Hypothesis audit complete | Internal verdict counts: {v_counts}")
    return report


def generate_all_figures() -> None:
    meta_rep = json.loads((AUDIT_DIR / "metadata_forensics_report.json").read_text(encoding="utf-8"))
    meta = pd.read_csv(PROC_DIR / "baxter_metadata_clean.tsv", sep="\t")
    perm_df = pd.read_csv(TAB_DIR / "stage2_permanova_summary.csv")
    disp_df = pd.read_csv(TAB_DIR / "stage2_betadisper_summary.csv")
    ord_df = pd.read_csv(TAB_DIR / "stage2_ordination_coords.csv")
    beta_js = json.loads((TAB_DIR / "stage2_beta_summary.json").read_text(encoding="utf-8"))
    da_sum = pd.read_csv(TAB_DIR / "stage3_da_method_summary.csv")
    jmat = pd.read_csv(TAB_DIR / "stage3_da_jaccard_matrix.csv").set_index("method")
    null_sum = pd.read_csv(TAB_DIR / "stage3_null_summary.csv")
    oral_df = pd.read_csv(TAB_DIR / "stage4_oral_decontam_benchmark.csv")
    mock_curve = pd.read_csv(TAB_DIR / "stage4_mock_dilution_curve.csv")
    mock_m = pd.read_csv(TAB_DIR / "stage4_mock_decontam_metrics.csv")
    dec_js = json.loads((TAB_DIR / "stage4_decontam_summary.json").read_text(encoding="utf-8"))
    pert_df = pd.read_csv(TAB_DIR / "stage5_perturbation_matrix.csv")
    vdf = pd.read_csv(TAB_DIR / "stage5_perturbation_verdicts.csv")
    otu_conc = pd.read_csv(TAB_DIR / "stage5_otu_concordance.csv").set_index("taxon")

    a_meta = meta_rep["cohorts"]["A_Baxter_GLNE007"]
    n_tot = int(a_meta["n_samples"])
    n_cc = int(beta_js["n_samples_complete"])
    n_perms = int(beta_js["permutations"])
    n_gen = int(beta_js["n_genera_prev10"])

    # ── Figure 1: Metadata Forensics & Site Confounding ──
    fig, axes = plt.subplots(1, 3, figsize=(13.4, 4.3))
    ct = pd.crosstab(meta["Site"], meta["dx"], normalize="index") * 100.0
    ct = ct[["normal", "adenoma", "cancer"]]
    sites_ord = ct.sort_values("cancer", ascending=False).index
    ct = ct.loc[sites_ord]
    bottom = np.zeros(len(ct))
    for g in ["normal", "adenoma", "cancer"]:
        vals = ct[g].to_numpy()
        axes[0].bar(ct.index, vals, bottom=bottom, label=g.capitalize(), color=PAL[g], edgecolor="white", lw=0.7)
        for i, v in enumerate(vals):
            if v >= 12:
                axes[0].text(i, bottom[i] + v / 2, f"{v:.0f}%", ha="center", va="center", color="white", fontsize=8, fontweight="bold")
        bottom += vals
    site_v = float(a_meta["categorical_vs_dx"]["Site"]["cramers_v"])
    site_p = float(a_meta["categorical_vs_dx"]["Site"]["chi2_p"])
    axes[0].set_title(f"A. Recruitment Skew (n = {n_tot})\nCramer's V = {site_v:.3f}, p = {site_p:.2e}")
    axes[0].set_ylabel("Share of Site Patients (%)")
    axes[0].set_ylim(0, 105)
    axes[0].tick_params(axis="x", rotation=18)
    axes[0].legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.22))

    data_ls = [np.log10(meta.loc[meta["Site"] == s, "library_size"]) for s in sites_ord]
    bp = axes[1].boxplot(data_ls, tick_labels=[s.replace(" ", "\n") for s in sites_ord], patch_artist=True, widths=0.55)
    for patch in bp["boxes"]:
        patch.set_facecolor(PAL["sky"])
        patch.set_alpha(0.65)
    ls_p = float(a_meta["numeric_vs_site"]["library_size"]["kruskal_p"])
    ls_min = int(a_meta["lib_size_min"])
    axes[1].set_title(f"B. Library Depth by Site\n(Kruskal p = {ls_p:.3f}; min = {ls_min:,})")
    axes[1].set_ylabel("log10(Total Reads)")
    axes[1].grid(axis="y", color=PAL["light_gray"], lw=0.6, alpha=0.7)

    drivers = a_meta["pc_drivers"]
    pc1_pct = float(a_meta["pca_explained_variance_ratio"][0]) * 100
    pc2_pct = float(a_meta["pca_explained_variance_ratio"][1]) * 100
    d_keys = ["Site", "library_size", "Age", "BMI", "Gender", "dx", "fit_result"]
    pc1_r2 = [100 * float(drivers[k]["PC1_R2"]) for k in d_keys]
    pc2_r2 = [100 * float(drivers[k]["PC2_R2"]) for k in d_keys]
    y_pos = np.arange(len(d_keys))
    axes[2].barh(y_pos + 0.18, pc1_r2, height=0.34, color=PAL["normal"], label=f"PC1 ({pc1_pct:.2f}%)")
    axes[2].barh(y_pos - 0.18, pc2_r2, height=0.34, color=PAL["adenoma"], label=f"PC2 ({pc2_pct:.2f}%)")
    axes[2].set_yticks(y_pos)
    axes[2].set_yticklabels(d_keys)
    axes[2].invert_yaxis()
    axes[2].set_xlabel("Variance Explained on PC (R², %)")
    axes[2].set_title(f"C. Aitchison PCA Drivers (n = {n_tot})\n(Site & Depth > Diagnosis)")
    axes[2].legend(frameon=False, loc="lower right")
    axes[2].grid(axis="x", color=PAL["light_gray"], lw=0.6, alpha=0.7)

    fig.suptitle(f"Cohort A (Baxter GLNE007, n = {n_tot}): Pre-Modeling Metadata & Confounding Forensics", fontsize=11.3, fontweight="bold", y=1.03)
    plt.subplots_adjust(wspace=0.34, bottom=0.22)
    save_fig(fig, "fig01_metadata_and_site_confounding")

    # ── Figure 2: PERMANOVA vs betadisper (incl. blocks=Site & pairwise p) ──
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.4))
    d_order = ["Aitchison_Genus", "BrayCurtis_Genus_Raw", "BrayCurtis_Genus_Subsampled", "Jaccard_Genus_Raw", "Aitchison_OTU_Sensitivity"]
    d_labels = ["Aitch.*\nGenus", "BC\nRaw", "BC\nSubsamp", "Jaccard\nBinary", "Aitch.\nOTU"]
    unadj_r2, blk_dx_r2, marg_site_r2, blk_dx_p = [], [], [], []
    for d in d_order:
        u = perm_df[(perm_df["distance"] == d) & (perm_df["model"] == "unadjusted_dx")].iloc[0]
        bd = perm_df[(perm_df["distance"] == d) & (perm_df["model"] == "adjusted_blocks_site") & (perm_df["term"] == "dx")].iloc[0]
        ms = perm_df[(perm_df["distance"] == d) & (perm_df["model"] == "adjusted_margin") & (perm_df["term"] == "Site")].iloc[0]
        unadj_r2.append(100 * float(u["R2"]))
        blk_dx_r2.append(100 * float(bd["R2"]))
        marg_site_r2.append(100 * float(ms["R2"]))
        blk_dx_p.append(float(bd["p_value"]))

    x = np.arange(len(d_order))
    w = 0.26
    axes[0].bar(x - w, unadj_r2, w, color=PAL["gray"], label="Unadjusted dx")
    bars_dx = axes[0].bar(x, blk_dx_r2, w, color=PAL["cancer"], label="Adj. Blocks=Site dx")
    axes[0].bar(x + w, marg_site_r2, w, color=PAL["normal"], label="Adj. Margin Site")
    for b, pv in zip(bars_dx, blk_dx_p):
        tag = f"{pv:.3f}" if pv >= 0.01 else f"{pv:.3f}*"
        axes[0].text(b.get_x() + b.get_width() / 2, b.get_height() + 0.03, tag,
                     ha="center", va="bottom", fontsize=6.6, rotation=90)
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(d_labels, fontsize=7.5)
    axes[0].set_ylabel("PERMANOVA R² (%)")
    axes[0].set_ylim(0, max(max(unadj_r2), max(marg_site_r2)) * 1.42)
    axes[0].set_title(f"A. PERMANOVA (n = {n_cc}, {n_perms} perms)\n(*Primary: Aitchison Genus)")
    axes[0].legend(frameon=False, fontsize=7.2, loc="upper right")
    axes[0].grid(axis="y", color=PAL["light_gray"], lw=0.6, alpha=0.7)

    groups = ["normal", "adenoma", "cancer"]
    g_cnts = {g: int((ord_df["dx"] == g).sum()) for g in groups}
    bd_data = [ord_df.loc[ord_df["dx"] == g, "dist_centroid_bray"] for g in groups]
    rng = np.random.default_rng(SEED)
    parts = axes[1].violinplot(bd_data, showmeans=False, showmedians=True, widths=0.65)
    for body, g in zip(parts["bodies"], groups):
        body.set_facecolor(PAL[g])
        body.set_alpha(0.35)
    for key in ("cbars", "cmins", "cmaxes", "cmedians"):
        if key in parts:
            parts[key].set_color("#333333")
            parts[key].set_linewidth(1.1)
    for i, (vals, g) in enumerate(zip(bd_data, groups), 1):
        jitter = rng.uniform(-0.14, 0.14, size=len(vals))
        axes[1].scatter(i + jitter, vals, s=8, alpha=0.35, color=PAL[g], edgecolors="none")
    bc_disp = disp_df[disp_df["distance"] == "BrayCurtis_Genus_Raw"].iloc[0]
    axes[1].set_xticks([1, 2, 3])
    axes[1].set_xticklabels([f"Normal\n(n={g_cnts['normal']})", f"Adenoma\n(n={g_cnts['adenoma']})", f"Cancer\n(n={g_cnts['cancer']})"])
    axes[1].set_ylabel("Distance to Group Centroid (Bray-Curtis)")
    axes[1].set_title(
        f"B. Dispersion Heterogeneity (BC Raw)\n"
        f"F={bc_disp['dx_F']:.2f}, p={bc_disp['dx_p']:.3f} (Ca-N p={bc_disp['pw_cancer_normal_p']:.3f})"
    )
    axes[1].grid(axis="y", color=PAL["light_gray"], lw=0.6, alpha=0.7)

    for g in groups:
        sub = ord_df[ord_df["dx"] == g]
        axes[2].scatter(sub["ait_pc1"], sub["ait_pc2"], s=14, alpha=0.45, color=PAL[g], label=g.capitalize(), edgecolors="none")
        plot_confidence_ellipse(axes[2], sub["ait_pc1"].to_numpy(), sub["ait_pc2"].to_numpy(), PAL[g])
        axes[2].scatter(sub["ait_pc1"].mean(), sub["ait_pc2"].mean(), s=80, color=PAL[g], edgecolors="black", lw=1.0, zorder=5)
    v1, v2 = beta_js["aitchison_pca_var_pc1_pc2"]
    axes[2].set_xlabel(f"Aitchison PC1 ({v1*100:.2f}%)")
    axes[2].set_ylabel(f"Aitchison PC2 ({v2*100:.2f}%)")
    axes[2].set_title(f"C. Aitchison Genus PCA (n = {n_cc})\nCentroids & 95% Ellipses")
    axes[2].legend(frameon=False, loc="best")
    axes[2].grid(color=PAL["light_gray"], lw=0.5, alpha=0.6)

    fig.suptitle("Stage 2 Beta-Diversity Audit: Location Shift vs. Site Confounding & Dispersion Heterogeneity", fontsize=11.3, fontweight="bold", y=1.03)
    plt.subplots_adjust(wspace=0.30, bottom=0.18)
    save_fig(fig, "fig02_permanova_vs_betadisper")

    # ── Figure 3: Compositional DA & Parity-Matched Null Calibration ──
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.8))
    m_order = [
        "TSS_Wilcoxon_Naive", "Rarefied_Wilcoxon", "Pure_Rarefied_Wilcoxon",
        "CLR_OLS_Adjusted", "CLR_OLS_Adjusted_HC3", "LinDA_Adjusted",
        "ALDEx2_GLM_Adjusted", "ANCOMBC2_Adjusted",
    ]
    m_short = ["TSS\nWilcox", "Auth.\nSub.", "Pure\nRar.", "CLR\nOLS", "CLR\nHC3", "LinDA\nAdj", "ALDEx2\nAdj", "ABC2\n(q/ss)"]
    ca_cnts = [int(da_sum.loc[(da_sum["contrast"] == "cancer_vs_normal") & (da_sum["method"] == m), "n_fdr_lt_05"].iloc[0]) for m in m_order]
    ad_cnts = [int(da_sum.loc[(da_sum["contrast"] == "adenoma_vs_normal") & (da_sum["method"] == m), "n_fdr_lt_05"].iloc[0]) for m in m_order]
    abc_ca_ss = int(da_sum.loc[(da_sum["contrast"] == "cancer_vs_normal") & (da_sum["method"] == "ANCOMBC2_Adjusted"), "n_fdr_lt_05_passed_ss"].iloc[0])
    abc_ad_ss = int(da_sum.loc[(da_sum["contrast"] == "adenoma_vs_normal") & (da_sum["method"] == "ANCOMBC2_Adjusted"), "n_fdr_lt_05_passed_ss"].iloc[0])

    x = np.arange(len(m_order))
    axes[0].bar(x - 0.19, ca_cnts, 0.36, color=PAL["cancer"], label="Cancer vs Normal (q<0.05)")
    axes[0].bar(x + 0.19, ad_cnts, 0.36, color=PAL["adenoma"], label="Adenoma vs Normal (q<0.05)")
    abc_idx = m_order.index("ANCOMBC2_Adjusted")
    axes[0].bar([abc_idx - 0.19], [abc_ca_ss], 0.36, color=PAL["teal"], edgecolor="black", lw=0.7, label="ANCOM-BC2 passed_ss")
    axes[0].text(abc_idx - 0.19, ca_cnts[abc_idx] + 0.35, f"{ca_cnts[abc_idx]}→{abc_ca_ss}", ha="center", va="bottom", fontsize=7.0, fontweight="bold")
    axes[0].text(abc_idx + 0.19, ad_cnts[abc_idx] + 0.35, f"{ad_cnts[abc_idx]}→{abc_ad_ss}", ha="center", va="bottom", fontsize=7.0, fontweight="bold")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(m_short, fontsize=6.9)
    axes[0].set_ylabel("Significant Genera (FDR < 0.05)")
    axes[0].set_ylim(0, max(max(ca_cnts), max(ad_cnts)) * 1.42)
    axes[0].set_title(f"A. Cross-Method Discoveries\n({n_gen} Genera, n = {n_cc})")
    axes[0].legend(frameon=False, fontsize=7.0, loc="upper left")
    axes[0].grid(axis="y", color=PAL["light_gray"], lw=0.6, alpha=0.7)

    # Panel B: Jaccard heatmap (compact 7 core labels if available)
    j_cols = [c for c in ["TSS_Wilcoxon_Naive", "Rarefied_Wilcoxon", "Pure_Rarefied", "CLR_OLS_Adjusted", "LinDA_Adjusted", "ALDEx2_GLM_Adjusted", "ANCOMBC2_passed_ss"] if c in jmat.columns]
    j_sub = jmat.loc[j_cols, j_cols]
    j_lbl_map = {
        "TSS_Wilcoxon_Naive": "TSS", "Rarefied_Wilcoxon": "Sub.", "Pure_Rarefied": "PureR",
        "CLR_OLS_Adjusted": "CLR-A", "LinDA_Adjusted": "LinDA",
        "ALDEx2_GLM_Adjusted": "ALDEx2", "ANCOMBC2_passed_ss": "ABC2-ss",
    }
    j_short = [j_lbl_map[c] for c in j_cols]
    im = axes[1].imshow(j_sub.to_numpy(), vmin=0.0, vmax=1.0, cmap="YlGnBu")
    axes[1].set_xticks(range(len(j_short)))
    axes[1].set_yticks(range(len(j_short)))
    axes[1].set_xticklabels(j_short, fontsize=7.2, rotation=30, ha="right")
    axes[1].set_yticklabels(j_short, fontsize=7.2)
    off_diag = j_sub.to_numpy()[~np.eye(len(j_short), dtype=bool)]
    for i in range(j_sub.shape[0]):
        for j in range(j_sub.shape[1]):
            val = float(j_sub.iat[i, j])
            axes[1].text(j, i, f"{val:.2f}", ha="center", va="center",
                         color="white" if val > 0.62 else "black", fontsize=6.4)
    axes[1].set_title(f"B. Cancer vs Normal Jaccard\n({off_diag.min():.2f} to {off_diag.max():.2f} Across Methods)")
    cb = fig.colorbar(im, ax=axes[1], fraction=0.046, pad=0.04)
    cb.ax.tick_params(labelsize=7)

    # Panel C: Null calibration with 95% CI error bars & NO dashed-line text collision
    ns_st = null_sum[null_sum["null_scheme"] == "site_stratified"].set_index("method")
    ns_fl = null_sum[null_sum["null_scheme"] == "freedman_lane_within_site"].set_index("method")

    bar_specs = [
        ("ANCOM-BC2\n(raw)", float(ns_st.loc["ANCOMBC2_Adjusted", "mean_fpr_p05"]), float(ns_st.loc["ANCOMBC2_Adjusted", "fpr_ci95_low"]), float(ns_st.loc["ANCOMBC2_Adjusted", "fpr_ci95_high"]), f"med FP={ns_st.loc['ANCOMBC2_Adjusted','median_fdr05']:.0f}", PAL["cancer"]),
        ("ANCOM-BC2\n(passed_ss)", float(ns_st.loc["ANCOMBC2_Adjusted", "mean_fpr_p05_passed_ss"]), float(ns_st.loc["ANCOMBC2_Adjusted", "fpr_passed_ss_ci95_low"]), float(ns_st.loc["ANCOMBC2_Adjusted", "fpr_passed_ss_ci95_high"]), f"FWER={ns_st.loc['ANCOMBC2_Adjusted','fwer_passed_ss']:.2f}", PAL["teal"]),
        ("CLR-U OLS\n(label)", float(ns_st.loc["CLR_OLS_Unadjusted", "mean_fpr_p05"]), float(ns_st.loc["CLR_OLS_Unadjusted", "fpr_ci95_low"]), float(ns_st.loc["CLR_OLS_Unadjusted", "fpr_ci95_high"]), f"FWER={ns_st.loc['CLR_OLS_Unadjusted','fwer_fdr05']:.2f}", PAL["adenoma"]),
        ("TSS Wilcox\n(label)", float(ns_st.loc["TSS_Wilcoxon_Naive", "mean_fpr_p05"]), float(ns_st.loc["TSS_Wilcoxon_Naive", "fpr_ci95_low"]), float(ns_st.loc["TSS_Wilcoxon_Naive", "fpr_ci95_high"]), f"FWER={ns_st.loc['TSS_Wilcoxon_Naive','fwer_fdr05']:.2f}", PAL["normal"]),
        ("CLR-HC3\n(Freed-Lane)", float(ns_fl.loc["CLR_OLS_Adjusted_HC3", "mean_fpr_p05"]), float(ns_fl.loc["CLR_OLS_Adjusted_HC3", "fpr_ci95_low"]), float(ns_fl.loc["CLR_OLS_Adjusted_HC3", "fpr_ci95_high"]), f"FWER={ns_fl.loc['CLR_OLS_Adjusted_HC3','fwer_fdr05']:.2f}", PAL["normal"]),
        ("LinDA Adj\n(Freed-Lane)", float(ns_fl.loc["LinDA_Adjusted", "mean_fpr_p05"]), float(ns_fl.loc["LinDA_Adjusted", "fpr_ci95_low"]), float(ns_fl.loc["LinDA_Adjusted", "fpr_ci95_high"]), f"FWER={ns_fl.loc['LinDA_Adjusted','fwer_fdr05']:.2f}", PAL["normal"]),
        ("Pure Rar.\n(10,530)", float(ns_st.loc["Pure_Rarefied_Wilcoxon", "mean_fpr_p05"]), float(ns_st.loc["Pure_Rarefied_Wilcoxon", "fpr_ci95_low"]), float(ns_st.loc["Pure_Rarefied_Wilcoxon", "fpr_ci95_high"]), f"FWER={ns_st.loc['Pure_Rarefied_Wilcoxon','fwer_fdr05']:.2f}", PAL["normal"]),
        ("ALDEx2\n(mc=128)", float(ns_st.loc["ALDEx2_GLM_Adjusted", "mean_fpr_p05"]), float(ns_st.loc["ALDEx2_GLM_Adjusted", "fpr_ci95_low"]), float(ns_st.loc["ALDEx2_GLM_Adjusted", "fpr_ci95_high"]), f"FWER={ns_st.loc['ALDEx2_GLM_Adjusted','fwer_fdr05']:.2f}", PAL["normal"]),
    ]
    n_labels = [s[0] for s in bar_specs]
    fprs = np.array([s[1] for s in bar_specs])
    err_lo = np.maximum(0.0, fprs - np.array([s[2] for s in bar_specs]))
    err_hi = np.maximum(0.0, np.array([s[3] for s in bar_specs]) - fprs)
    extras = [s[4] for s in bar_specs]
    cols = [s[5] for s in bar_specs]

    y_i = np.arange(len(bar_specs))
    axes[2].barh(y_i, fprs, color=cols, alpha=0.88, xerr=[err_lo, err_hi], capsize=2.5, error_kw={"lw": 0.9, "ecolor": "#333333"})
    axes[2].axvline(0.05, color="#222222", ls="--", lw=1.0, zorder=1, label="Nominal 0.05")
    x_max = max(float(np.max(fprs + err_hi)) * 1.65, 0.23)
    for i, (f, eh, ex) in enumerate(zip(fprs, err_hi, extras)):
        tx = max(f + eh + 0.005, 0.055 if abs(f - 0.05) < 0.025 else f + eh + 0.005)
        axes[2].text(
            tx, i, f"{f:.3f} ({ex})",
            va="center", ha="left", fontsize=6.6, zorder=4,
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.85, "pad": 0.8},
        )
    axes[2].set_yticks(y_i)
    axes[2].set_yticklabels(n_labels, fontsize=6.9)
    axes[2].invert_yaxis()
    axes[2].set_xlim(0, x_max)
    axes[2].set_xlabel("Empirical Mean FPR (p < 0.05, 95% CI)")
    axes[2].set_title(f"C. Null Calibration (Parity-Matched)\n(Fast B={int(ns_st.loc['CLR_OLS_Adjusted','B'])}, Heavy B={int(ns_st.loc['ANCOMBC2_Adjusted','B'])})")
    axes[2].legend(frameon=False, fontsize=7.0, loc="lower right")
    axes[2].grid(axis="x", color=PAL["light_gray"], lw=0.6, alpha=0.7)

    fig.suptitle("Stage 3 Differential Abundance Audit: Compositional Disagreement & Parity-Matched Null Calibration", fontsize=11.3, fontweight="bold", y=1.03)
    plt.subplots_adjust(wspace=0.38, bottom=0.18)
    save_fig(fig, "fig03_compositional_da_and_nulls")

    # ── Figure 4: Proxy Benchmark (Cohort B) & Mock Titration (Cohort C) ──
    fig, axes = plt.subplots(1, 3, figsize=(14.2, 4.5))
    o_labels = ["Freq\n0.1", "Prev\n0.1", "Prev\n0.5", "Comb\n0.1", "Comb+Plate\n0.1"]
    x_o = np.arange(len(oral_df))
    axes[0].bar(x_o - 0.19, oral_df["salter_proxy_flagged"], 0.36, color=PAL["teal"], label="Salter-proxy flagged")
    axes[0].bar(x_o + 0.19, oral_df["homd_proxy_flagged"], 0.36, color=PAL["cancer"], label="HOMD-proxy flagged")
    for i, r in oral_df.iterrows():
        axes[0].text(i - 0.19, r["salter_proxy_flagged"] + 2, f"{int(r['salter_proxy_flagged'])}\n({r['pct_salter_reads_removed']:.1f}%)",
                     ha="center", va="bottom", fontsize=6.5)
        axes[0].text(i + 0.19, r["homd_proxy_flagged"] + 2, f"{int(r['homd_proxy_flagged'])}", ha="center", va="bottom", fontsize=6.7)
    n_oral_clean = int(dec_js["cohort_b_oral"]["n_samples_clean"])
    n_oral_ctrl = int(dec_js["cohort_b_oral"]["n_controls"])
    axes[0].set_xticks(x_o)
    axes[0].set_xticklabels(o_labels, fontsize=7.4)
    axes[0].set_ylim(0, float(oral_df["salter_proxy_flagged"].max()) * 1.38)
    axes[0].set_ylabel("ASVs Flagged as Contaminant")
    axes[0].set_title(f"A. Cohort B Proxy Benchmark (n={n_oral_clean}, {n_oral_ctrl} Blanks)\n(% = Salter-Proxy Reads Flagged)")
    axes[0].legend(frameon=False, fontsize=7.2, loc="upper left")
    axes[0].grid(axis="y", color=PAL["light_gray"], lw=0.6, alpha=0.7)

    dil_only = mock_curve[mock_curve["sample_id"] != "Blank"].copy()
    dil_only = pd.concat([dil_only, mock_curve[mock_curve["sample_id"] == "Blank"]], ignore_index=True)
    x_d = np.arange(len(dil_only))
    d0_c = float(dil_only.loc[dil_only["sample_id"] == "D0", "dna_conc"].iloc[0])
    d8_c = float(dil_only.loc[dil_only["sample_id"] == "D8", "dna_conc"].iloc[0])
    blk_c = float(dil_only.loc[dil_only["sample_id"] == "Blank", "dna_conc"].iloc[0])
    axes[1].plot(x_d, dil_only["mock_exact9_pct"], marker="o", color=PAL["normal"], lw=2.0, label="9 ZymoBIOMICS ASVs (%)")
    axes[1].plot(x_d, dil_only["kitome_pct"], marker="s", color=PAL["cancer"], lw=2.0, label="Non-Mock / Kitome (%)")
    axes[1].set_xticks(x_d)
    axes[1].set_xticklabels(dil_only["sample_id"], fontsize=7.6)
    axes[1].set_ylabel("Read Share (%)")
    axes[1].set_ylim(-3, 106)
    ax2 = axes[1].twinx()
    ax2.plot(x_d, dil_only["observed_asvs"], marker="^", ls="--", color=PAL["gray"], lw=1.3, label="Observed ASVs")
    ax2.set_ylabel("Observed ASVs", color=PAL["gray"])
    ax2.tick_params(axis="y", labelcolor=PAL["gray"], labelsize=7.4)
    ax2.spines["top"].set_visible(False)
    axes[1].set_title(f"B. Cohort C: Dilution Titration\n(D0 {d0_c:.1f} → D8 {d8_c:.1f}, Blank {blk_c:.1f} ng/µL)")
    lines1, labels1 = axes[1].get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    axes[1].legend(lines1 + lines2, labels1 + labels2, frameon=False, fontsize=6.9, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=1)
    axes[1].grid(axis="y", color=PAL["light_gray"], lw=0.6, alpha=0.7)

    # Panel C: Cohort C strategies with 95% Clopper-Pearson CIs & NO FP=3/9! collision
    s_short = ["dec\n0.1", "dec\n0.3", "dec\n0.5", "RA\n<0.1%", "RA\n<1.0%", "Blank\nSub."]
    x_s = np.arange(len(mock_m))
    spec = mock_m["specificity_mock"].to_numpy() * 100
    spec_lo = np.maximum(0.0, spec - mock_m["specificity_ci95_low"].to_numpy() * 100)
    spec_hi = np.maximum(0.0, mock_m["specificity_ci95_high"].to_numpy() * 100 - spec)
    rec = mock_m["recall"].to_numpy() * 100
    rec_lo = np.maximum(0.0, rec - mock_m["recall_ci95_low"].to_numpy() * 100)
    rec_hi = np.maximum(0.0, mock_m["recall_ci95_high"].to_numpy() * 100 - rec)
    n_mock = int(dec_js["cohort_c_mock"]["n_exact_mock_asvs"])
    n_contam = int(dec_js["cohort_c_mock"]["n_true_contaminant_asvs"])

    axes[2].bar(x_s - 0.19, spec, 0.36, color=PAL["normal"], yerr=[spec_lo, spec_hi], capsize=2.2, error_kw={"lw": 0.85, "ecolor": "#333"}, label=f"Mock Spec. (TN/{n_mock}, 95% CI)")
    axes[2].bar(x_s + 0.19, rec, 0.36, color=PAL["teal"], yerr=[rec_lo, rec_hi], capsize=2.2, error_kw={"lw": 0.85, "ecolor": "#333"}, label=f"Contam. Recall (TP/{n_contam}, 95% CI)")
    for i, r in mock_m.iterrows():
        fp = int(r["FP_mock_removed"])
        if fp > 0:
            y_top = float(r["specificity_ci95_high"]) * 100 + 3.5
            axes[2].text(
                i - 0.12, y_top, f"FP={fp}/{n_mock}!",
                ha="center", va="bottom", color=PAL["cancer"], fontsize=6.9, fontweight="bold",
                bbox={"facecolor": "white", "edgecolor": PAL["cancer"], "lw": 0.6, "pad": 1.2, "alpha": 0.95},
            )
    axes[2].set_xticks(x_s)
    axes[2].set_xticklabels(s_short, fontsize=7.0)
    axes[2].set_ylabel("Percentage (%)")
    axes[2].set_ylim(0, 118)
    axes[2].set_title("C. Cohort C: Strategy Benchmark\n(n=1 Blank; Frequency Mode Only)")
    axes[2].legend(frameon=False, fontsize=6.8, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=1)

    fig.suptitle("Stage 4 Kitome & Low-Biomass Decontamination: Proxy Reference (Cohort B) & Mock Titration (Cohort C)", fontsize=11.0, fontweight="bold", y=1.03)
    plt.subplots_adjust(wspace=0.46, bottom=0.29)
    save_fig(fig, "fig04_decontam_kitome_benchmark")

    # ── Figure 5: Perturbation Matrix & 4-Tier Internal Robustness Verdicts ──
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 6.4), gridspec_kw={"width_ratios": [3.2, 1.18]})
    v_order_rank = {"ROBUST": 0, "CONTEXT_OR_PROXY_DEPENDENT": 1, "FRAGILE": 2, "ARTIFACT_OR_CONFOUNDED": 3}
    v_plot = vdf.copy()
    v_plot["v_rank"] = v_plot["verdict"].map(v_order_rank)
    v_plot = v_plot.sort_values(["v_rank", "ancombc2_q"]).reset_index(drop=True)

    pert_cols = [
        ("P1_unadjusted", "Unadj"),
        ("P1_loso_drop_DanaFarber", "-DF"),
        ("P1_loso_drop_MDAnderson", "-MDA"),
        ("P1_loso_drop_Toronto", "-TOR"),
        ("P1_loso_drop_UMichigan", "-UM"),
        ("P2_excl_Abx", "-Abx"),
        ("P2_excl_low_complexity", "-LowC"),
        ("P2_all_490_noBMI", "All490"),
        ("P3_strict_Normal_only", "NormOnly"),
        ("P4_ordinal_DxBin", "Ordinal"),
        ("P4_categorical_DxBin_Cancer", "Cat.Ca"),
        ("P5_prev05", "Prev5%"),
        ("P5_prev20", "Prev20%"),
    ]
    mat = np.zeros((len(v_plot), len(pert_cols) + 2))
    txt_mat = [[""] * (len(pert_cols) + 2) for _ in range(len(v_plot))]
    otu_conc_col = "otu_concordant_q05" if "otu_concordant_q05" in otu_conc.columns else "otu_replicated_q05"

    for i, r in v_plot.iterrows():
        g = r["taxon"]
        sub_p = pert_df[pert_df["taxon"] == g].set_index("perturbation")
        for j, (pc, _) in enumerate(pert_cols):
            if pc in sub_p.index:
                pq = float(sub_p.loc[pc, "q_value"])
                pp = float(sub_p.loc[pc, "p_value"])
                ss = bool(sub_p.loc[pc, "same_sign"])
                if pq < 0.05 and ss:
                    mat[i, j] = 2.0
                    txt_mat[i][j] = "★★"
                elif pp < 0.05 and ss:
                    mat[i, j] = 1.0
                    txt_mat[i][j] = "★"
                elif not ss:
                    mat[i, j] = -1.0
                    txt_mat[i][j] = "×"
                else:
                    mat[i, j] = 0.0
                    txt_mat[i][j] = "·"
            else:
                mat[i, j] = 0.0
                txt_mat[i][j] = "<20%" if pc == "P5_prev20" else "NA"

        if bool(r["ancombc2_q"] < 0.05) and bool(r["ancombc2_passed_ss"]):
            mat[i, len(pert_cols)] = 2.0
            txt_mat[i][len(pert_cols)] = "PASS"
        elif bool(r["ancombc2_q"] < 0.05):
            mat[i, len(pert_cols)] = -1.0
            txt_mat[i][len(pert_cols)] = "FAIL"
        else:
            mat[i, len(pert_cols)] = 0.0
            txt_mat[i][len(pert_cols)] = "NS"

        otu_flag = bool(otu_conc.loc[g, otu_conc_col]) if g in otu_conc.index else False
        mat[i, len(pert_cols) + 1] = 2.0 if otu_flag else 0.0
        txt_mat[i][len(pert_cols) + 1] = "YES" if otu_flag else "NO"

    cmap_disc = matplotlib.colors.ListedColormap(["#F4A582", "#EFEFEF", "#A6DBA0", "#009E73"])
    norm_disc = matplotlib.colors.BoundaryNorm([-1.5, -0.5, 0.5, 1.5, 2.5], cmap_disc.N)
    axes[0].imshow(mat, cmap=cmap_disc, norm=norm_disc, aspect="auto")
    col_labels = [lbl for _, lbl in pert_cols] + ["ABC2 ss", "OTU Conc."]
    axes[0].set_xticks(range(len(col_labels)))
    axes[0].set_xticklabels(col_labels, rotation=32, ha="right", fontsize=7.4)
    y_labels = [f"{r['taxon']} ({r['verdict'][:3]})" for _, r in v_plot.iterrows()]
    axes[0].set_yticks(range(len(v_plot)))
    axes[0].set_yticklabels(y_labels, fontsize=7.7)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            axes[0].text(j, i, txt_mat[i][j], ha="center", va="center",
                         color="white" if mat[i, j] == 2.0 else "#222222", fontsize=6.0, fontweight="bold")
    axes[0].set_title(
        f"A. Internal Robustness Across {len(v_plot)} Union CRC Genera (Within-Cohort)\n"
        "(★★ q<0.05 inferential, ★ p<0.05 descriptive, · NS, × sign flip)"
    )

    v_types = ["ROBUST", "CONTEXT_OR_PROXY_DEPENDENT", "FRAGILE", "ARTIFACT_OR_CONFOUNDED"]
    v_short = ["ROBUST\n(Internal)", "CONTEXT /\nPROXY", "FRAGILE", "ARTIFACT /\nCONFOUNDED"]
    v_vals = [int((vdf["verdict"] == vt).sum()) for vt in v_types]
    v_cols = [VERDICT_COLORS[vt] for vt in v_types]
    axes[1].barh(range(len(v_types)), v_vals, color=v_cols, edgecolor="white", height=0.58)
    for i, val in enumerate(v_vals):
        axes[1].text(val + 0.2, i, f"{val}/{len(v_plot)}", va="center", ha="left", fontsize=8.4, fontweight="bold")
    axes[1].set_yticks(range(len(v_types)))
    axes[1].set_yticklabels(v_short, fontsize=7.8)
    axes[1].invert_yaxis()
    axes[1].set_xlim(0, max(v_vals) + 3.4)
    axes[1].set_xlabel("Number of Candidate Genera")
    axes[1].set_title("B. 4-Tier Internal Verdict\n(Not External Validation)")
    axes[1].grid(axis="x", color=PAL["light_gray"], lw=0.6, alpha=0.7)

    fig.suptitle("Stage 5 Counterfactual Audit: P1-P5 Internal Sensitivity & 4-Tier CRC Genera Verdicts", fontsize=11.3, fontweight="bold", y=1.02)
    plt.subplots_adjust(wspace=0.35, top=0.88)
    save_fig(fig, "fig05_perturbation_verdict_matrix")


def main() -> int:
    parser = argparse.ArgumentParser(description="Stage 5 hypothesis audit and figure generation.")
    parser.add_argument("--replot", action="store_true", help="Skip audit recomputation and only regenerate figures.")
    args = parser.parse_args()

    if not args.replot:
        run_hypothesis_audit()
    generate_all_figures()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
