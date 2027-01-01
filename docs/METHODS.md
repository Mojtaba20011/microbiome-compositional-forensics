# Statistical Methodology Reference

## 1. Beta-Diversity & Dispersion (`src/02_beta_diversity_and_dispersion.R`)
- **Pre-specified primary distance:** `Aitchison_Genus` (Euclidean distance on CLR-transformed genus counts with `>= 10%` prevalence and `pseudocount = 0.5`).
- **Sensitivity distances:** `BrayCurtis_Genus_Raw`, `BrayCurtis_Genus_Subsampled`, `Jaccard_Genus_Raw` (binary presence/absence), and `Aitchison_OTU_Sensitivity`.
- **PERMANOVA (`vegan::adonis2`, 999 permutations):**
  1. `unadjusted_dx`: `dmat ~ dx` (free permutations)
  2. `adjusted_margin`: `dmat ~ dx + Site + Age + Gender + BMI`, `by = "margin"` (free permutations; quantifies `Site` and covariates)
  3. `adjusted_blocks_site`: `dmat ~ dx + Age + Gender + BMI`, `by = "margin"`, `permute::how(blocks = Site)` (controls covariates while preserving multi-center block structure)
  4. `strata_site_dx`: `dmat ~ dx`, `permute::how(blocks = Site)`
- **Homogeneity of dispersion (`vegan::betadisper` + `permutest`, 999 permutations):**
  - Global tests by `dx` and `Site`, order-invariant pairwise comparisons (`normal-adenoma`, `normal-cancer`, `adenoma-cancer`), and **within-Site** dispersion sensitivity across each clinical center.

## 2. Compositional Differential Abundance (`src/03_compositional_da_and_nulls.R`)
- **Evaluated on the exact `115`-genus universe (`>= 10%` prevalence, `n = 488` complete cases):**
  - `TSS_Wilcoxon_Naive`: total-sum-scaled proportions + Wilcoxon rank-sum test + BH FDR.
  - `Rarefied_Wilcoxon`: author subsampled+filtered counts (depth `6,344–9,988`), padded with 28 absent genera to `115` (`Common Universe`).
  - `Rarefied_Wilcoxon_Active87`: identical table with BH FDR computed strictly over the `87` non-zero genera (`Active Universe`).
  - `Pure_Rarefied_Wilcoxon`: `vegan::rrarefy` at exact equal depth `10,530` (minimum raw library size, no OTU post-filtering).
  - `CLR_OLS_Unadjusted` and `CLR_OLS_Adjusted`: CLR (`pseudocount = 0.5`) + OLS.
  - `CLR_OLS_Adjusted_HC3`: heteroskedasticity-consistent covariance estimator (`sandwich::vcovHC(..., type = "HC3")`).
  - `LinDA_Adjusted`: CLR-OLS followed by kernel-density mode bias correction (Zhou et al., 2022).
  - `ALDEx2_GLM_Adjusted`: `ALDEx2::aldex.clr` (`mc.samples = 128`, `denom = "all"`) + `aldex.glm` (BH on `dxcancer:pval`, plus native `dxcancer:pval.holm` recorded in output).
  - `ANCOMBC2_Adjusted`: `ANCOMBC::ancombc2` (`struc_zero = TRUE`, `neg_lb = TRUE`, `pseudo_sens = TRUE`, BH FDR).
- **OLS Diagnostics:** Breusch-Pagan heteroskedasticity test, Shapiro-Wilk residual normality test, and `SE_HC3 / SE_OLS` ratio.
- **Pseudocount Sensitivity:** compares `pseudocount ∈ {0.1, 0.5, 1.0}` and multiplicative zero replacement (`zCompositions::cmultRepl(..., method = "CZM")`).

## 3. Null Calibration & Confidence Intervals
- **Observed/Null parameter parity:** `ANCOM-BC2` uses `struc_zero = TRUE, neg_lb = TRUE, pseudo_sens = TRUE` and `ALDEx2` uses `mc.samples = 128` in both observed and null runs.
- **Scheme A (`freedman_lane_within_site`, `B = 500`):** fits reduced model `Y ~ Site + Age + Gender + BMI`, permutes residuals within `Site` using a shared sample index (preserving cross-taxon correlation and `dx` confounding structure), reconstructs `Y* = Yhat + e*`, and refits `CLR_OLS_Adjusted`, `CLR_OLS_Adjusted_HC3`, and `LinDA_Adjusted`.
- **Scheme B (`site_stratified`, `B_fast = 500`, `B_heavy = 100`):** shuffles `dx` strictly within `Site` for all methods.
- **Uncertainty:** reports 95% t-interval for mean empirical FPR (`p < 0.05`) and exact 95% Clopper-Pearson binomial CI for FWER (`P(>= 1 FDR < 0.05 FP)`).

## 4. Decontamination Benchmarks (`src/04_decontam_kitome_audit.R`)
- **Cohort B (Oral 16S):** **Reference-based Proxy Benchmark** (NOT ground truth) comparing `decontam::isContaminant` (`frequency`, `prevalence`, `combined`, plate-batched) against Salter (2014) and HOMD reference lists with 95% Clopper-Pearson CIs.
- **Cohort C (Karstens Mock Dilution):** titration across `D0`–`D8` + `n = 1` blank (`frequency` mode only; `prevalence` mode unavailable) evaluated against the 9 exact ZymoBIOMICS V4 ASVs with 95% Clopper-Pearson CIs.

## 5. Ordinal vs. Categorical Stage Modeling (`src/05b_perturbation_battery.R`)
- Compares 5-tier linear ordinal coding (`Normal=0` to `Cancer=4`) against a 5-level categorical factor (`Dx_Bin`, reference `Normal`) using a nested F-test (`anova(fit_ord, fit_cat)`) to detect departures from the equal-spacing assumption.
