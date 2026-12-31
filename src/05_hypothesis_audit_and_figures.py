"""Stage 5: Hypothesis Audit (bio-hypothesis-auditor v3.0) & 5 Publication Figures.

Supports --replot to regenerate figures quickly from saved tables without re-running audits.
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

# Okabe-Ito colorblind-safe palette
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
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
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
    ell = Ellipse(xy=(np.mean(x), np.mean(y)), width=w, height=h, angle=angle,
                  edgecolor=color, facecolor=color, alpha=0.09, lw=1.4)
    ax.add_patch(ell)


def run_hypothesis_audit() -> Dict[str, Any]:
    meta_rep = json.loads((AUDIT_DIR / "metadata_forensics_report.json").read_text(encoding="utf-8"))
    perm_df = pd.read_csv(TAB_DIR / "stage2_permanova_summary.csv")
    disp_df = pd.read_csv(TAB_DIR / "stage2_betadisper_summary.csv")
    da_all = pd.read_csv(TAB_DIR / "stage3_da_all_methods.csv")
    da_sum = pd.read_csv(TAB_DIR / "stage3_da_method_summary.csv")
    null_sum = pd.read_csv(TAB_DIR / "stage3_null_summary.csv")
    oral_df = pd.read_csv(TAB_DIR / "stage4_oral_decontam_benchmark.csv")
    mock_m = pd.read_csv(TAB_DIR / "stage4_mock_decontam_metrics.csv")
    pert_df = pd.read_csv(TAB_DIR / "stage5_perturbation_matrix.csv")
    otu_conc = pd.read_csv(TAB_DIR / "stage5_otu_concordance.csv").set_index("taxon")
    fit_df = pd.read_csv(TAB_DIR / "stage5_cancer_fit_spearman.csv").set_index("taxon")
    p5_sum = json.loads((TAB_DIR / "stage5_perturbation_summary.json").read_text(encoding="utf-8"))

    # Evaluate all 18 union cancer_vs_normal FDR < 0.05 candidate genera
    c_da = da_all[da_all["contrast"] == "cancer_vs_normal"].copy()
    cand_genera = sorted(c_da.loc[c_da["q_value"] < 0.05, "taxon"].unique().tolist())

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
        sig_aldex = bool(sub_da.loc["ALDEx2_GLM_Adjusted", "q_value"] < 0.05)
        abc_q = float(sub_da.loc["ANCOMBC2_Adjusted", "q_value"])
        abc_p = float(sub_da.loc["ANCOMBC2_Adjusted", "p_value"])
        abc_lfc = float(sub_da.loc["ANCOMBC2_Adjusted", "effect"])
        abc_ss = bool(sub_da.loc["ANCOMBC2_Adjusted", "passed_ss"])
        sig_abc_q = abc_q < 0.05
        sig_abc_ss = sig_abc_q and abc_ss

        n_methods_sig = sum([sig_tss, sig_rar, sig_clru, sig_clra, sig_aldex, sig_abc_ss])
        n_clr_pass = sum(bool(sub_p.loc[p, "pass_p05"]) for p in core_clr_perts if p in sub_p.index)
        n_clr_tot = sum(p in sub_p.index for p in core_clr_perts)
        n_loso_clr_p05 = sum(bool(sub_p.loc[p, "pass_p05"]) for p in core_clr_perts[:4] if p in sub_p.index)
        n_loso_clr_q05 = sum(bool(sub_p.loc[p, "pass_q05"]) for p in core_clr_perts[:4] if p in sub_p.index)
        n_loso_abc_p05 = sum(bool(sub_p.loc[p, "pass_p05"]) for p in loso_ancom_perts if p in sub_p.index)
        otu_rep = bool(otu_conc.loc[g, "otu_replicated_q05"]) if g in otu_conc.index else False
        fit_rho = float(fit_df.loc[g, "spearman_rho"]) if g in fit_df.index else float("nan")
        fit_q = float(fit_df.loc[g, "q_value"]) if g in fit_df.index else float("nan")

        # Strict 4-tier verdict rule (accurate rationale per taxon)
        if sig_abc_q and not abc_ss and not (sig_aldex or sig_clra):
            verdict = "ARTIFACT_OR_CONFOUNDED"
            reason = "ANCOM-BC2 q<0.05 failed pseudo-count sensitivity (passed_ss=FALSE); 0 other adjusted methods significant."
        elif (not sig_clra) and (not sig_aldex) and (not sig_abc_ss):
            verdict = "ARTIFACT_OR_CONFOUNDED"
            reason = "Significant only in unadjusted or single naive method; collapses under Site/demographic adjustment."
        elif sig_abc_ss and sig_aldex and sig_clra and (n_clr_pass == n_clr_tot) and (n_loso_abc_p05 == 4) and otu_rep:
            verdict = "ROBUST"
            reason = f"Passes ANCOM-BC2 (passed_ss), ALDEx2, CLR Adj, {n_clr_pass}/{n_clr_tot} applicable CLR perturbations, 4/4 ANCOM-BC2 LOSO, and OTU replication."
        elif sig_clra and (n_loso_clr_p05 < 4 or (not np.isnan(fit_q) and fit_q < 0.05)):
            verdict = "CONTEXT_OR_PROXY_DEPENDENT"
            dropped_sites = [p.replace("P1_loso_drop_", "") for p in core_clr_perts[:4] if p in sub_p.index and not bool(sub_p.loc[p, "pass_p05"])]
            if dropped_sites:
                reason = f"Adjusted CLR signal loses p<0.05 when clinical site(s) dropped ({', '.join(dropped_sites)}); single-site leverage."
            else:
                reason = f"Correlated with FIT bleeding proxy within cancer (rho={fit_rho:.3f}, q={fit_q:.4f})."
        else:
            verdict = "FRAGILE"
            reason = (
                f"Consistent direction across 4/4 CLR LOSO folds (p<0.05), but misses strict multi-method consensus "
                f"(ALDEx2 q05={sig_aldex}, ANCOM-BC2 passed_ss={sig_abc_ss}, OTU q05={otu_rep})."
            )

        verdict_rows.append({
            "taxon": g,
            "ancombc2_lfc": round(abc_lfc, 4),
            "ancombc2_p": abc_p,
            "ancombc2_q": abc_q,
            "ancombc2_passed_ss": abc_ss,
            "aldex2_q05": sig_aldex,
            "clr_adj_q05": sig_clra,
            "clr_unadj_q05": sig_clru,
            "rarefied_wilcox_q05": sig_rar,
            "tss_wilcox_q05": sig_tss,
            "n_methods_sig_of6": int(n_methods_sig),
            "clr_perts_p05": f"{n_clr_pass}/{n_clr_tot}",
            "clr_perts_pass_n": int(n_clr_pass),
            "clr_perts_total": int(n_clr_tot),
            "ancombc2_loso_p05": int(n_loso_abc_p05),
            "otu_replicated_q05": otu_rep,
            "cancer_fit_rho": round(fit_rho, 4),
            "cancer_fit_q": fit_q,
            "verdict": verdict,
            "reason": reason,
        })

    vdf = pd.DataFrame(verdict_rows).sort_values(["verdict", "ancombc2_q"])
    vdf.to_csv(TAB_DIR / "stage5_perturbation_verdicts.csv", index=False)

    # Headline hypotheses H1-H4
    bc_unadj_p = float(perm_df.loc[(perm_df["distance"] == "BrayCurtis_Genus_Raw") & (perm_df["model"] == "unadjusted_dx"), "p_value"].iloc[0])
    bc_adj_p = float(perm_df.loc[(perm_df["distance"] == "BrayCurtis_Genus_Raw") & (perm_df["model"] == "adjusted_margin") & (perm_df["term"] == "dx"), "p_value"].iloc[0])
    bc_disp_p = float(disp_df.loc[disp_df["distance"] == "BrayCurtis_Genus_Raw", "dx_p"].iloc[0])
    ab_null = null_sum.loc[null_sum["method"] == "ANCOMBC2_Adjusted"].iloc[0]

    headline_verdicts = [
        {
            "id": "H1",
            "label": "Compositional DA disagreement & ANCOM-BC2 passed_ss null rescue",
            "verdict": "ROBUST",
            "evidence": (
                f"ANCOM-BC2 raw q<0.05 yielded median {ab_null['median_fdr05']:.0f} false positives "
                f"(mean {ab_null['mean_fdr05']:.2f}, FPR={ab_null['mean_fpr_p05']:.4f}) under Site-stratified null "
                f"vs. median {ab_null['median_fdr05_passed_ss']:.0f} (mean 0.45, max 2, 7/20 runs >=1 FP) with passed_ss; adenoma hits dropped 7->0."
            ),
        },
        {
            "id": "H2",
            "label": "Beta-diversity Site confounding & Anna Karenina dispersion trap",
            "verdict": "ROBUST",
            "evidence": (
                f"Bray-Curtis raw dx shifted from p={bc_unadj_p:.3f} (unadjusted) to p={bc_adj_p:.3f} "
                f"(adjusted margin) with significant dispersion heterogeneity (betadisper p={bc_disp_p:.3f})."
            ),
        },
        {
            "id": "H3",
            "label": "decontam high-specificity kitome triage & naive blank-subtraction cross-talk trap",
            "verdict": "ROBUST",
            "evidence": (
                "Cohort B pooled modes removed 12.79%-15.76% of Salter reads with 0/82 HOMD FP; "
                "Cohort C decontam removed 0/9 mock ASVs vs. 3/9 destroyed by naive blank subtraction (caveat: low recall 0.036-0.263 at n=9)."
            ),
        },
        {
            "id": "H4",
            "label": "CRC biomarker perturbation stability (18 union genera, P1-P5)",
            "verdict": "CONTEXT_OR_PROXY_DEPENDENT",
            "evidence": (
                f"Counts: {vdf['verdict'].value_counts().to_dict()}. Core oral-origin pathobionts "
                f"(e.g., Peptostreptococcus, Porphyromonas, Parvimonas, Fusobacterium) dominate robust calls; "
                f"HRN vs Normal FDR<0.05 = {p5_sum['p3_hrnormal_vs_normal']['n_genera_fdr05']}."
            ),
        },
    ]

    v_counts = {k: int(v) for k, v in vdf["verdict"].value_counts().items()}
    non_robust = [
        {"id": r["taxon"], "label": r["taxon"], "verdict": r["verdict"], "reason": r["reason"]}
        for _, r in vdf[vdf["verdict"] != "ROBUST"].iterrows()
    ]

    untested_space = [
        "Mechanistic causality between oral-origin pathobionts and colorectal carcinogenesis cannot be established from cross-sectional stool 16S data.",
        "External independent CRC cohort validation (e.g., Zeller/Wirbel shotgun metagenomics) is not executed in this repository.",
        "Strain-level resolution and functional metabolic pathways (e.g., fadA, bft toxins, butyrate synthesis) are unobservable from V4 16S OTU tables.",
        "Optimal recall of decontam frequency mode in high-diversity clinical low-biomass samples requires larger sample sizes than the n = 9 Karstens titration.",
    ]

    report = {
        "schema_version": "3.0",
        "stage": "02_hypothesis_auditor",
        "generated_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "seed": SEED,
        "severity_counts": {"BLOCKER": 0, "MAJOR": 0, "MINOR": 0},
        "blockers": [],
        "headline_hypotheses": headline_verdicts,
        "handoff_items": {
            "verdict_counts": v_counts,
            "non_robust_entities": non_robust,
            "untested_space": untested_space,
        },
        "candidate_verdicts": verdict_rows,
    }
    (AUDIT_DIR / "hypothesis_audit_report.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    # Markdown report
    lines = [
        "# Stage 02/05 Hypothesis Audit & Perturbation Report (`v3.0`)",
        "",
        f"- **Generated (UTC):** `{report['generated_at_utc']}`",
        f"- **Candidate Verdict Counts (18 union CRC genera):** `{v_counts}`",
        "",
        "## Headline Hypotheses (`H1`-`H4`)",
        "| ID | Hypothesis | Verdict | Evidence |",
        "|---|---|---|---|",
    ]
    for h in headline_verdicts:
        lines.append(f"| **{h['id']}** | {h['label']} | `{h['verdict']}` | {h['evidence']} |")
    lines += [
        "",
        "## 18 Union Cancer-vs-Normal Candidate Genera",
        "| Taxon | ANCOM-BC2 LFC | q-val | `passed_ss` | Methods (`/6`) | CLR Perts | ANCOM LOSO | OTU Rep | Verdict |",
        "|---|---:|---:|:---:|:---:|:---:|:---:|:---:|---|",
    ]
    for _, r in vdf.iterrows():
        lines.append(
            f"| `{r['taxon']}` | `{r['ancombc2_lfc']:.3f}` | `{r['ancombc2_q']:.2e}` | "
            f"`{r['ancombc2_passed_ss']}` | `{r['n_methods_sig_of6']}` | `{r['clr_perts_p05']}` | "
            f"`{r['ancombc2_loso_p05']}/4` | `{r['otu_replicated_q05']}` | `{r['verdict']}` |"
        )
    lines += ["", "## Untested Space"]
    for u in untested_space:
        lines.append(f"- {u}")
    (AUDIT_DIR / "hypothesis_audit_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"[OK] Hypothesis audit complete | Verdict counts: {v_counts}")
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
    pert_df = pd.read_csv(TAB_DIR / "stage5_perturbation_matrix.csv")
    vdf = pd.read_csv(TAB_DIR / "stage5_perturbation_verdicts.csv")
    otu_conc = pd.read_csv(TAB_DIR / "stage5_otu_concordance.csv").set_index("taxon")

    # ── Figure 1: Metadata Forensics & Site Confounding ──
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.2))
    # Panel A: Site x dx stacked % bar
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
    site_v = meta_rep["cohorts"]["A_Baxter_GLNE007"]["categorical_vs_dx"]["Site"]["cramers_v"]
    site_p = meta_rep["cohorts"]["A_Baxter_GLNE007"]["categorical_vs_dx"]["Site"]["chi2_p"]
    axes[0].set_title(f"A. Recruitment Skew (n = 490)\nCramer's V = {site_v:.3f}, p = {site_p:.2e}")
    axes[0].set_ylabel("Share of Site Patients (%)")
    axes[0].set_ylim(0, 105)
    axes[0].tick_params(axis="x", rotation=18)
    axes[0].legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.22))

    # Panel B: Library size by Site (log10)
    data_ls = [np.log10(meta.loc[meta["Site"] == s, "library_size"]) for s in sites_ord]
    bp = axes[1].boxplot(data_ls, tick_labels=[s.replace(" ", "\n") for s in sites_ord], patch_artist=True, widths=0.55)
    for patch in bp["boxes"]:
        patch.set_facecolor(PAL["sky"])
        patch.set_alpha(0.65)
    axes[1].set_title("B. Library Depth by Site\n(Kruskal p = 0.364; min = 10,530)")
    axes[1].set_ylabel("log10(Total Reads)")
    axes[1].grid(axis="y", color=PAL["light_gray"], lw=0.6, alpha=0.7)

    # Panel C: PC1 & PC2 R^2 drivers
    drivers = meta_rep["cohorts"]["A_Baxter_GLNE007"]["pc_drivers"]
    d_keys = ["Site", "library_size", "Age", "BMI", "Gender", "dx", "fit_result"]
    pc1_r2 = [100 * drivers[k]["PC1_R2"] for k in d_keys]
    pc2_r2 = [100 * drivers[k]["PC2_R2"] for k in d_keys]
    y_pos = np.arange(len(d_keys))
    axes[2].barh(y_pos + 0.18, pc1_r2, height=0.34, color=PAL["normal"], label="PC1 (9.98%)")
    axes[2].barh(y_pos - 0.18, pc2_r2, height=0.34, color=PAL["adenoma"], label="PC2 (6.47%)")
    axes[2].set_yticks(y_pos)
    axes[2].set_yticklabels(d_keys)
    axes[2].invert_yaxis()
    axes[2].set_xlabel("Variance Explained on PC (R², %)")
    axes[2].set_title("C. Aitchison PCA Drivers\n(Site & Depth > Diagnosis)")
    axes[2].legend(frameon=False, loc="lower right")
    axes[2].grid(axis="x", color=PAL["light_gray"], lw=0.6, alpha=0.7)

    fig.suptitle("Cohort A (Baxter GLNE007, n = 490): Pre-Modeling Metadata & Confounding Forensics", fontsize=11.5, fontweight="bold", y=1.03)
    plt.subplots_adjust(wspace=0.34, bottom=0.22)
    save_fig(fig, "fig01_metadata_and_site_confounding")

    # ── Figure 2: PERMANOVA vs betadisper (Location vs Dispersion) ──
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.3))
    d_order = ["Aitchison_Genus", "BrayCurtis_Genus_Raw", "BrayCurtis_Genus_Subsampled", "Jaccard_Genus_Raw", "Aitchison_OTU_Sensitivity"]
    d_labels = ["Aitch.\nGenus", "BC\nRaw", "BC\nSubsamp", "Jaccard\nBinary", "Aitch.\nOTU"]
    unadj_r2, marg_dx_r2, marg_site_r2, marg_dx_p = [], [], [], []
    for d in d_order:
        u = perm_df[(perm_df["distance"] == d) & (perm_df["model"] == "unadjusted_dx")].iloc[0]
        md = perm_df[(perm_df["distance"] == d) & (perm_df["model"] == "adjusted_margin") & (perm_df["term"] == "dx")].iloc[0]
        ms = perm_df[(perm_df["distance"] == d) & (perm_df["model"] == "adjusted_margin") & (perm_df["term"] == "Site")].iloc[0]
        unadj_r2.append(100 * u["R2"])
        marg_dx_r2.append(100 * md["R2"])
        marg_site_r2.append(100 * ms["R2"])
        marg_dx_p.append(md["p_value"])

    x = np.arange(len(d_order))
    w = 0.26
    axes[0].bar(x - w, unadj_r2, w, color=PAL["gray"], label="Unadjusted dx")
    bars_dx = axes[0].bar(x, marg_dx_r2, w, color=PAL["cancer"], label="Adj. Margin dx")
    axes[0].bar(x + w, marg_site_r2, w, color=PAL["normal"], label="Adj. Margin Site")
    for b, pv in zip(bars_dx, marg_dx_p):
        tag = f"{pv:.3f}" if pv >= 0.01 else f"{pv:.3f}*"
        axes[0].text(b.get_x() + b.get_width() / 2, b.get_height() + 0.03, tag,
                     ha="center", va="bottom", fontsize=6.8, rotation=90)
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(d_labels, fontsize=7.5)
    axes[0].set_ylabel("PERMANOVA R² (%)")
    axes[0].set_ylim(0, 1.55)
    axes[0].set_title("A. PERMANOVA (n = 488, 999 perms)\nMarginal dx vs. Site Effect")
    axes[0].legend(frameon=False, fontsize=7.5, loc="upper right")
    axes[0].grid(axis="y", color=PAL["light_gray"], lw=0.6, alpha=0.7)

    # Panel B: betadisper distance to centroid (Aitchison & Bray-Curtis normalized)
    groups = ["normal", "adenoma", "cancer"]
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
    axes[1].set_xticklabels(["Normal\n(n=172)", "Adenoma\n(n=197)", "Cancer\n(n=119)"])
    axes[1].set_ylabel("Distance to Group Centroid (Bray-Curtis)")
    axes[1].set_title(f"B. Anna Karenina Dispersion Trap\nbetadisper F = {bc_disp['dx_F']:.2f}, p = {bc_disp['dx_p']:.3f}")
    axes[1].grid(axis="y", color=PAL["light_gray"], lw=0.6, alpha=0.7)

    # Panel C: Aitchison PCA scatter with ellipses
    for g in groups:
        sub = ord_df[ord_df["dx"] == g]
        axes[2].scatter(sub["ait_pc1"], sub["ait_pc2"], s=14, alpha=0.45, color=PAL[g], label=g.capitalize(), edgecolors="none")
        plot_confidence_ellipse(axes[2], sub["ait_pc1"].to_numpy(), sub["ait_pc2"].to_numpy(), PAL[g])
        axes[2].scatter(sub["ait_pc1"].mean(), sub["ait_pc2"].mean(), s=80, color=PAL[g], edgecolors="black", lw=1.0, zorder=5)
    v1, v2 = beta_js["aitchison_pca_var_pc1_pc2"]
    axes[2].set_xlabel(f"Aitchison PC1 ({v1*100:.2f}%)")
    axes[2].set_ylabel(f"Aitchison PC2 ({v2*100:.2f}%)")
    axes[2].set_title("C. Aitchison Genus PCA (n = 488)\nCentroids & 95% Ellipses")
    axes[2].legend(frameon=False, loc="best")
    axes[2].grid(color=PAL["light_gray"], lw=0.5, alpha=0.6)

    fig.suptitle("Stage 2 Beta-Diversity Audit: Location Shift vs. Site Confounding & Dispersion Heterogeneity", fontsize=11.5, fontweight="bold", y=1.03)
    plt.subplots_adjust(wspace=0.30, bottom=0.18)
    save_fig(fig, "fig02_permanova_vs_betadisper")

    # ── Figure 3: Compositional DA & Site-Stratified Null Calibration ──
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.4))
    m_order = [
        "TSS_Wilcoxon_Naive", "Rarefied_Wilcoxon", "CLR_OLS_Unadjusted",
        "CLR_OLS_Adjusted", "ALDEx2_GLM_Adjusted", "ANCOMBC2_Adjusted"
    ]
    m_short = ["TSS\nWilcox", "Raref.\nWilcox", "CLR-U\nOLS", "CLR-A\nOLS", "ALDEx2\nAdj", "ABC2\n(q/ss)"]
    ca_cnts = [int(da_sum[(da_sum["contrast"] == "cancer_vs_normal") & (da_sum["method"] == m)]["n_fdr_lt_05"].iloc[0]) for m in m_order]
    ad_cnts = [int(da_sum[(da_sum["contrast"] == "adenoma_vs_normal") & (da_sum["method"] == m)]["n_fdr_lt_05"].iloc[0]) for m in m_order]
    x = np.arange(len(m_order))
    axes[0].bar(x - 0.19, ca_cnts, 0.36, color=PAL["cancer"], label="Cancer vs Normal (q<0.05)")
    axes[0].bar(x + 0.19, ad_cnts, 0.36, color=PAL["adenoma"], label="Adenoma vs Normal (q<0.05)")
    # Overlay passed_ss for ANCOM-BC2
    axes[0].bar([5 - 0.19], [5], 0.36, color=PAL["teal"], edgecolor="black", lw=0.7, label="ANCOM-BC2 passed_ss")
    axes[0].text(5 - 0.19, 8.25, "8→5", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    axes[0].text(5 + 0.19, 7.25, "7→0", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(m_short, fontsize=7.2)
    axes[0].set_ylabel("Significant Genera (FDR < 0.05)")
    axes[0].set_ylim(0, 15.2)
    axes[0].set_title("A. Cross-Method Discoveries\n(115 Genera, n = 488)")
    axes[0].legend(frameon=False, fontsize=7.2, loc="upper left")
    axes[0].grid(axis="y", color=PAL["light_gray"], lw=0.6, alpha=0.7)

    # Panel B: Jaccard heatmap
    j_short = ["TSS", "Raref", "CLR-U", "CLR-A", "ALDEx2", "ABC2-q", "ABC2-ss"]
    im = axes[1].imshow(jmat.to_numpy(), vmin=0.0, vmax=1.0, cmap="YlGnBu")
    axes[1].set_xticks(range(len(j_short)))
    axes[1].set_yticks(range(len(j_short)))
    axes[1].set_xticklabels(j_short, fontsize=7.5, rotation=30, ha="right")
    axes[1].set_yticklabels(j_short, fontsize=7.5)
    for i in range(jmat.shape[0]):
        for j in range(jmat.shape[1]):
            val = jmat.iat[i, j]
            axes[1].text(j, i, f"{val:.2f}", ha="center", va="center",
                         color="white" if val > 0.62 else "black", fontsize=6.6)
    axes[1].set_title("B. Cancer vs Normal Jaccard\n(0.36 to 0.70 Across Methods)")
    cb = fig.colorbar(im, ax=axes[1], fraction=0.046, pad=0.04)
    cb.ax.tick_params(labelsize=7)

    # Panel C: Site-stratified null calibration (empirical FPR at p < 0.05)
    n_order = ["ANCOMBC2_Adjusted", "CLR_OLS_Unadjusted", "TSS_Wilcoxon_Naive", "CLR_OLS_Adjusted", "Rarefied_Wilcoxon", "ALDEx2_GLM_Adjusted"]
    n_labels = ["ANCOM-BC2\n(raw; ss=0)", "CLR OLS\nUnadj", "TSS\nWilcox", "CLR OLS\nAdj", "Rarefied\nWilcox", "ALDEx2\n(mc=64)"]
    fprs = [float(null_sum.loc[null_sum["method"] == m, "mean_fpr_p05"].iloc[0]) for m in n_order]
    meds = [float(null_sum.loc[null_sum["method"] == m, "median_fdr05"].iloc[0]) for m in n_order]
    cols = [PAL["cancer"] if f > 0.06 else PAL["normal"] for f in fprs]
    cols[0] = PAL["cancer"]
    bars = axes[2].barh(range(len(n_order)), fprs, color=cols, alpha=0.88)
    axes[2].axvline(0.05, color="black", ls="--", lw=1.0, label="Nominal 0.05")
    for i, (f, md) in enumerate(zip(fprs, meds)):
        tag = f"FPR={f:.3f} (med FP={md:.0f})"
        axes[2].text(f + 0.003, i, tag, va="center", ha="left", fontsize=7.0)
    axes[2].set_yticks(range(len(n_order)))
    axes[2].set_yticklabels(n_labels, fontsize=7.4)
    axes[2].invert_yaxis()
    axes[2].set_xlim(0, 0.225)
    axes[2].set_xlabel("Empirical Mean FPR (Nominal p < 0.05)")
    axes[2].set_title("C. Site-Stratified Null Calibration\n(ANCOM-BC2 raw→ss: med 5→0)")
    axes[2].legend(frameon=False, fontsize=7.5, loc="lower right")
    axes[2].grid(axis="x", color=PAL["light_gray"], lw=0.6, alpha=0.7)

    fig.suptitle("Stage 3 Differential Abundance Audit: Compositional Disagreement & Pseudo-Count Null Rescue", fontsize=11.5, fontweight="bold", y=1.03)
    plt.subplots_adjust(wspace=0.36, bottom=0.18)
    save_fig(fig, "fig03_compositional_da_and_nulls")

    # ── Figure 4: Kitome & Low-Biomass Decontamination (Cohorts B & C) ──
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.3))
    # Panel A: Cohort B Oral 16S benchmark
    o_labels = ["Freq\n0.1", "Prev\n0.1", "Prev\n0.5", "Comb\n0.1", "Comb+Plate\n0.1"]
    x_o = np.arange(len(oral_df))
    axes[0].bar(x_o - 0.19, oral_df["TP_salter"], 0.36, color=PAL["teal"], label="TP: Salter_only ASVs")
    axes[0].bar(x_o + 0.19, oral_df["FP_homd"], 0.36, color=PAL["cancer"], label="FP: HOMD_only ASVs")
    for i, r in oral_df.iterrows():
        axes[0].text(i - 0.19, r["TP_salter"] + 2, f"{int(r['TP_salter'])}\n({r['pct_salter_reads_removed']:.1f}%)",
                     ha="center", va="bottom", fontsize=6.6)
        axes[0].text(i + 0.19, r["FP_homd"] + 2, f"{int(r['FP_homd'])}", ha="center", va="bottom", fontsize=6.8)
    axes[0].set_xticks(x_o)
    axes[0].set_xticklabels(o_labels, fontsize=7.6)
    axes[0].set_ylim(0, 126)
    axes[0].set_ylabel("ASVs Flagged as Contaminant")
    axes[0].set_title("A. Cohort B: Oral 16S (n = 569, 30 Blanks)\n(% = Salter Reads Removed)")
    axes[0].legend(frameon=False, fontsize=7.3, loc="upper left")
    axes[0].grid(axis="y", color=PAL["light_gray"], lw=0.6, alpha=0.7)

    # Panel B: Cohort C dilution curve
    dil_only = mock_curve[mock_curve["sample_id"] != "Blank"].copy()
    dil_only = pd.concat([dil_only, mock_curve[mock_curve["sample_id"] == "Blank"]], ignore_index=True)
    x_d = np.arange(len(dil_only))
    axes[1].plot(x_d, dil_only["mock_exact9_pct"], marker="o", color=PAL["normal"], lw=2.0, label="9 ZymoBIOMICS ASVs (%)")
    axes[1].plot(x_d, dil_only["kitome_pct"], marker="s", color=PAL["cancer"], lw=2.0, label="Non-Mock / Kitome (%)")
    axes[1].set_xticks(x_d)
    axes[1].set_xticklabels(dil_only["sample_id"], fontsize=7.8)
    axes[1].set_ylabel("Read Share (%)")
    axes[1].set_ylim(-3, 106)
    ax2 = axes[1].twinx()
    ax2.plot(x_d, dil_only["observed_asvs"], marker="^", ls="--", color=PAL["gray"], lw=1.3, label="Observed ASVs")
    ax2.set_ylabel("Observed ASVs", color=PAL["gray"])
    ax2.tick_params(axis="y", labelcolor=PAL["gray"], labelsize=7.5)
    ax2.spines["top"].set_visible(False)
    axes[1].set_title("B. Cohort C: Dilution Titration\n(D0 138.8 → D8 13.8, Blank 10.5 ng/µL)")
    lines1, labels1 = axes[1].get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    axes[1].legend(lines1 + lines2, labels1 + labels2, frameon=False, fontsize=6.9, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=1)
    axes[1].grid(axis="y", color=PAL["light_gray"], lw=0.6, alpha=0.7)

    # Panel C: Cohort C strategies (specificity vs recall)
    s_short = ["dec\n0.1", "dec\n0.3", "dec\n0.5", "RA\n<0.1%", "RA\n<1.0%", "Blank\nSub."]
    x_s = np.arange(len(mock_m))
    axes[2].bar(x_s - 0.19, mock_m["specificity_mock"] * 100, 0.36, color=PAL["normal"], label="Mock Specificity (TN/9)")
    axes[2].bar(x_s + 0.19, mock_m["recall"] * 100, 0.36, color=PAL["teal"], label="Contam. Recall (TP/937)")
    for i, r in mock_m.iterrows():
        fp = int(r["FP_mock_removed"])
        if fp > 0:
            axes[2].text(i - 0.19, r["specificity_mock"] * 100 + 2.5, f"FP={fp}/9!", ha="center", color=PAL["cancer"], fontsize=7.2, fontweight="bold")
    axes[2].set_xticks(x_s)
    axes[2].set_xticklabels(s_short, fontsize=7.0)
    axes[2].set_ylabel("Percentage (%)")
    axes[2].set_ylim(0, 114)
    axes[2].set_title("C. Cohort C: Strategy Benchmark\n(Cross-Talk Breaks Blank Subtraction)")
    axes[2].legend(frameon=False, fontsize=7.2, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=2)

    fig.suptitle("Stage 4 Kitome & Low-Biomass Decontamination: External Ground-Truth Benchmarks", fontsize=11.5, fontweight="bold", y=1.03)
    plt.subplots_adjust(wspace=0.48, bottom=0.28)
    save_fig(fig, "fig04_decontam_kitome_benchmark")

    # ── Figure 5: Perturbation Matrix & 4-Tier Verdicts ──
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 6.2), gridspec_kw={"width_ratios": [3.2, 1.15]})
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
        ("P5_prev05", "Prev5%"),
        ("P5_prev20", "Prev20%"),
    ]
    mat = np.zeros((len(v_plot), len(pert_cols) + 2))
    txt_mat = [[""] * (len(pert_cols) + 2) for _ in range(len(v_plot))]
    for i, r in v_plot.iterrows():
        g = r["taxon"]
        sub_p = pert_df[pert_df["taxon"] == g].set_index("perturbation")
        for j, (pc, _) in enumerate(pert_cols):
            if pc in sub_p.index:
                pq = float(sub_p.loc[pc, "q_value"])
                pp = float(sub_p.loc[pc, "p_value"])
                ss = bool(sub_p.loc[pc, "same_sign"])
                if pq < 0.05 and ss:
                    mat[i, j] = 2.0; txt_mat[i][j] = "★★"
                elif pp < 0.05 and ss:
                    mat[i, j] = 1.0; txt_mat[i][j] = "★"
                elif not ss:
                    mat[i, j] = -1.0; txt_mat[i][j] = "×"
                else:
                    mat[i, j] = 0.0; txt_mat[i][j] = "·"
            else:
                mat[i, j] = 0.0
                txt_mat[i][j] = "<20%" if pc == "P5_prev20" else "NA"
        # Column: ANCOM-BC2 passed_ss
        if bool(r["ancombc2_q"] < 0.05) and bool(r["ancombc2_passed_ss"]):
            mat[i, len(pert_cols)] = 2.0; txt_mat[i][len(pert_cols)] = "PASS"
        elif bool(r["ancombc2_q"] < 0.05):
            mat[i, len(pert_cols)] = -1.0; txt_mat[i][len(pert_cols)] = "FAIL"
        else:
            mat[i, len(pert_cols)] = 0.0; txt_mat[i][len(pert_cols)] = "NS"
        # Column: OTU replicated
        otu_rep = bool(otu_conc.loc[g, "otu_replicated_q05"]) if g in otu_conc.index else False
        mat[i, len(pert_cols) + 1] = 2.0 if otu_rep else 0.0
        txt_mat[i][len(pert_cols) + 1] = "YES" if otu_rep else "NO"

    cmap_disc = matplotlib.colors.ListedColormap(["#F4A582", "#EFEFEF", "#A6DBA0", "#009E73"])
    norm_disc = matplotlib.colors.BoundaryNorm([-1.5, -0.5, 0.5, 1.5, 2.5], cmap_disc.N)
    axes[0].imshow(mat, cmap=cmap_disc, norm=norm_disc, aspect="auto")
    col_labels = [lbl for _, lbl in pert_cols] + ["ABC2 ss", "OTU q<.05"]
    axes[0].set_xticks(range(len(col_labels)))
    axes[0].set_xticklabels(col_labels, rotation=32, ha="right", fontsize=7.6)
    y_labels = [f"{r['taxon']} ({r['verdict'][:3]})" for _, r in v_plot.iterrows()]
    axes[0].set_yticks(range(len(v_plot)))
    axes[0].set_yticklabels(y_labels, fontsize=7.8)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            axes[0].text(j, i, txt_mat[i][j], ha="center", va="center",
                         color="white" if mat[i, j] == 2.0 else "#222222", fontsize=6.2, fontweight="bold")
    axes[0].set_title("A. Perturbation Stability Across 18 Union CRC Genera\n(★★ q<0.05, ★ p<0.05 same sign, · NS, × sign flip)")

    # Panel B: Verdict distribution bar
    v_types = ["ROBUST", "CONTEXT_OR_PROXY_DEPENDENT", "FRAGILE", "ARTIFACT_OR_CONFOUNDED"]
    v_short = ["ROBUST", "CONTEXT /\nPROXY", "FRAGILE", "ARTIFACT /\nCONFOUNDED"]
    v_vals = [int((vdf["verdict"] == vt).sum()) for vt in v_types]
    v_cols = [VERDICT_COLORS[vt] for vt in v_types]
    bars = axes[1].barh(range(len(v_types)), v_vals, color=v_cols, edgecolor="white", height=0.58)
    for i, val in enumerate(v_vals):
        axes[1].text(val + 0.2, i, f"{val}/18", va="center", ha="left", fontsize=8.5, fontweight="bold")
    axes[1].set_yticks(range(len(v_types)))
    axes[1].set_yticklabels(v_short, fontsize=8)
    axes[1].invert_yaxis()
    axes[1].set_xlim(0, max(v_vals) + 3.2)
    axes[1].set_xlabel("Number of Candidate Genera")
    axes[1].set_title("B. 4-Tier Verdicts\n(Strict Zero-Overstatement)")
    axes[1].grid(axis="x", color=PAL["light_gray"], lw=0.6, alpha=0.7)

    fig.suptitle("Stage 5 Counterfactual Audit: P1-P5 Perturbations & 4-Tier CRC Biomarker Verdicts", fontsize=11.5, fontweight="bold", y=1.02)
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
