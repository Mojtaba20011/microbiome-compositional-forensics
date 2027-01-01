# Pre-Registered Study Design & Falsifiable Hypotheses (`v2.0.0`)

## Overview

This repository audits compositional, rarefaction, dispersion, recruitment-confounding, and reagent-contamination pitfalls in 16S rRNA microbiome workflows across three open-access benchmark cohorts documented in [`DATA_PROVENANCE_AND_LICENSE.md`](./DATA_PROVENANCE_AND_LICENSE.md).

All analytical claims are evaluated against honest baselines, covariate-preserving permutation nulls (Freedman-Lane within `Site` and `Site`-stratified label permutations with 95% CIs), proxy/mock contamination benchmarks with exact Clopper-Pearson CIs, and strict four-tier **internal robustness** verdicts (`ROBUST`, `CONTEXT_OR_PROXY_DEPENDENT`, `FRAGILE`, `ARTIFACT_OR_CONFOUNDED`).

## Hypotheses (H1–H4)

| ID | Hypothesis | Primary Test & Baseline | Null / Falsification Check |
|---|---|---|---|
| **H1** | **Compositional & Rarefaction DA Disagreement:** Naive TSS Wilcoxon, author subsampled+filtered Wilcoxon (`Common 115` vs. `Active 87`), pure equal-depth rarefaction (`10,530`), and unadjusted CLR diverge from bias-corrected compositional models (`ANCOM-BC2` with `passed_ss`, `ALDEx2`, `LinDA`, `CLR-OLS-HC3`). | Compare all methods on the exact `115`-genus universe (`n = 488`), plus pseudocount sensitivity (`0.1, 0.5, 1.0, CZM`) and OLS diagnostics (Breusch-Pagan, Shapiro-Wilk). | Freedman-Lane residual permutation within `Site` (`B = 500`) + `Site`-stratified label permutation (`B_fast = 500`, `B_heavy = 100` with 100% observed/null parameter parity) and 95% CIs. |
| **H2** | **Beta-Diversity Location vs. Dispersion & Multi-Site Confounding:** Unadjusted `PERMANOVA` overstates `dx` variance explained due to `Site x dx` recruitment imbalance and group dispersion heterogeneity. | Pre-specified primary distance: `Aitchison_Genus`; 4 sensitivity distances. Compare `unadjusted_dx`, `adjusted_margin`, `adjusted_blocks_site`, and `strata_site_dx` (`vegan::adonis2`, 999 perms). | Global, pairwise, and within-Site `vegan::betadisper` / `permutest` tests with zero `NA` values. |
| **H3** | **Kitome & Low-Biomass Decontamination Audit:** `decontam::isContaminant` separates candidate contaminants from resident/mock taxa with predictable recall boundaries at low sample size and zero-blank/single-blank limits. | Cohort B: **Reference-based Proxy Benchmark** (Salter 2014 / HOMD; not definitive ground truth). Cohort C: mock dilution titration (`D0`–`D8` + `n = 1` blank; frequency mode only). | 95% Clopper-Pearson binomial CIs for every proportion; explicit reporting of `74.1%` unclassifiable ASVs in Cohort B and `prevalence_mode_available = FALSE` in Cohort C. |
| **H4** | **Internal Robustness & Stage-Model Sensitivity:** Apparent CRC genera vary across site leverage, clinical exclusions, ordinal vs. categorical disease coding, prevalence cutoffs, and OTU resolution. | `P1`–`P5` perturbation battery on the 18 union cancer-vs-normal genera, including `ANCOM-BC2 LOSO` (`passed_ss = TRUE`), categorical vs. ordinal nested F-test, and `OTU-level Concordance`. | Strict FDR-based (`q < 0.05`) `ROBUST` tier reserved for internal within-cohort stability only (not external validation). |

## Pipeline Stages

1. `src/00_fetch_data.py` — Fetches 11 checksum-locked files (`11.84 MiB`), verifies exact byte lengths and `SHA-256`.
2. `src/00b_stage0_5_env_and_inspect.py` & `src/01b_export_rdata_tables.R` — Exports Cohort B/C `phyloseq` objects and verifies integer count scales and peak RAM budget (`<= 10.0 GiB`).
3. `src/01_metadata_forensics.py` — Executes `bio-metadata-forensics v3.0` across Cohorts A–C.
4. `src/02_beta_diversity_and_dispersion.R` — `adonis2` (incl. `blocks = Site`) + global/pairwise/within-Site `betadisper`.
5. `src/03_compositional_da_and_nulls.R` — 10-workflow DA benchmark + OLS diagnostics + pseudocount sensitivity + Freedman-Lane (`B = 500`) & parity-matched `Site`-stratified nulls (`B_heavy = 100`) with 95% CIs.
6. `src/04_decontam_kitome_audit.R` — Cohort B proxy benchmark & Cohort C mock titration with 95% Clopper-Pearson CIs.
7. `src/05b_perturbation_battery.R` & `src/05_hypothesis_audit_and_figures.py` — `P1`–`P5` perturbations, ordinal vs. categorical test, `OTU-level Concordance`, strict FDR `ROBUST` verdicts, and 5 dynamic 300-DPI PNG+SVG figures.
8. `src/06_build_report.py` & `src/reconcile_numbers.py` — Single-source `key_metrics.json`, DocOnce Tactile Black `results/report.html`, and Audit-Runs-LAST `SHA-256` lock.
9. `src/run_pipeline.py` & `src/validate_inputs.py` — Unified CLI supporting `--mode benchmark` and `--mode generic --config <yaml>`.
