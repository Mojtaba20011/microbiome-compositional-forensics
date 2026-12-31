# Pre-Registered Study Design & Falsifiable Hypotheses

## Overview

This repository audits compositional, rarefaction, dispersion, recruitment-confounding, and reagent-contamination pitfalls in 16S rRNA microbiome workflows (Volume 2, Chapter 17) across three open-access benchmark cohorts documented in [`DATA_PROVENANCE_AND_LICENSE.md`](./DATA_PROVENANCE_AND_LICENSE.md).

All analytical claims will be evaluated against honest baselines, site-stratified permutation nulls, external ground-truth databases, and strict 4-tier non-overstated verdicts (`ROBUST`, `CONTEXT_OR_PROXY_DEPENDENT`, `FRAGILE`, `ARTIFACT_OR_CONFOUNDED`).

## Pre-Registered Hypotheses (H1-H4)

| ID | Hypothesis | Primary Test & Baseline | Null / Falsification Check |
|---|---|---|---|
| **H1** | **Compositional & Rarefaction Differential Abundance Trap:** Naive TSS Wilcoxon, rarefied Wilcoxon, and unadjusted CLR yield divergent and inflated differential abundance calls relative to bias-corrected compositional models (`ANCOMBC::ancombc2` with pseudo-count sensitivity `passed_ss` and `ALDEx2`). | Compare taxon-level calls on Baxter GLNE007 (`n = 490`, raw unrarefied vs. author subsampled/rarefied counts) across `ANCOMBC2`, `ALDEx2` (`Maaslin2` omitted from `r-base=4.4` conda env due to bioconda `biobase` solver conflict), naive TSS Wilcoxon, rarefied Wilcoxon, and unadjusted CLR. Report Jaccard overlap, effect-size concordance, and `passed_ss` attrition. | Site-stratified label permutation null FPR calibration verifying nominal control under `dx` shuffling within `Site`. |
| **H2** | **Beta-Diversity Location vs. Dispersion Trap & Multi-Site Confounding:** Unadjusted `PERMANOVA` overstates `dx` variance explained due to severe `Site x dx` recruitment imbalance (`Toronto`: `73.8%` adenoma; `MD Anderson`: `65.3%` normal; `Dana Farber`: `42.5%` cancer) and group dispersion heterogeneity (Anna Karenina principle). | Run `vegan::adonis2(by = "margin")` adjusted for `dx + Site + Age + Gender + BMI` paired with `vegan::betadisper` / `permutest` across **Aitchison**, **Bray-Curtis**, **Rarefied Bray-Curtis**, and **Jaccard** distances. | Compare marginal vs. sequential `adonis2` `R2` and test whether dispersion differences explain apparent centroid shifts (Anderson & Walsh 2013; Zaneveld et al. 2017). |
| **H3** | **Kitome & Low-Biomass Decontamination Audit:** Negative-control prevalence and DNA-concentration frequency models (`decontam::isContaminant`) separate reagent contaminants from true biological taxa, with predictable failure boundaries at extreme low biomass. | Evaluate `frequency`, `prevalence`, `combined`, and batch-aware modes on **Cohort B** (Davis/Proctor oral 16S) and **Cohort C** (Karstens 9-step mock dilution titration `D0` to `D8`). | Benchmark against orthogonal Salter (2014) contaminant DB + HOMD oral resident DB (Cohort B) and the known 8-species ZymoBIOMICS mock community (Cohort C) across dilution steps. |
| **H4** | **Confounder, Clinical Granularity & Counterfactual Perturbation Sensitivity:** Apparent CRC/adenoma biomarkers vary across clinical granularity, site adjustment, antibiotic exclusion, and prevalence/pseudo-count thresholds. | Execute perturbation families `P1-P5`: (1) `Site` unadjusted vs. adjusted, (2) exclude `Abx == 1` (`n = 5`), (3) `Normal` vs. `High Risk Normal`, (4) `Adenoma` vs. `adv Adenoma` vs. `Cancer` ordinal trend, (5) prevalence cutoffs (`5%/10%/20%`) and `passed_ss` filter. | Assign strict 4-tier verdicts reserving `ROBUST` for findings passing `100%` of applicable perturbations with clean null calibration. |

## Executed Pipeline Stages

1. `src/00_fetch_data.py` - Downloads all 11 verified files (`11.84 MiB`), verifies exact byte lengths, and locks SHA-256 digests in `data/raw/manifest_sha256.json`.
2. `src/00b_stage0_5_env_and_inspect.py` & `src/01b_export_rdata_tables.R` - Exports Cohort B/C `phyloseq` objects, verifies integer count scales and peak RAM budget (`0.1230 GiB <= 10.0 GiB`), and writes `results/audits/stage0_5_preflight.json`.
3. `src/01_metadata_forensics.py` - Executes `bio-metadata-forensics` v3.0 across Cohorts A-C and emits `results/audits/metadata_forensics_report.json`.
4. `src/02_beta_diversity_and_dispersion.R` - Executes `vegan::adonis2(by = "margin")` + `betadisper` across 5 distance matrices (WSL2 `microbiome-r`).
5. `src/03_compositional_da_and_nulls.R` - Executes `ANCOMBC::ancombc2` (with `passed_ss`), `ALDEx2`, naive TSS/rarefied Wilcoxon, unadjusted/adjusted CLR OLS, and `Site`-stratified permutation nulls (WSL2 `microbiome-r`).
6. `src/04_decontam_kitome_audit.R` - Audits Cohort B (oral mucosa + blanks + Salter/HOMD) and Cohort C (mock dilution titration) with `decontam::isContaminant` (WSL2 `microbiome-r`).
7. `src/05b_perturbation_battery.R` & `src/05_hypothesis_audit_and_figures.py` - Executes `P1-P5` perturbations, emits `results/audits/hypothesis_audit_report.json`, and generates 5 figures in 300-DPI PNG + vector SVG (`--replot`).
8. `src/06_build_report.py` & `src/reconcile_numbers.py` - Emits single-source `results/tables/key_metrics.json`, renders DocOnce Tactile Black `results/report.html`, and verifies the Audit-Runs-LAST SHA-256 lock (`--verify-lock`).
