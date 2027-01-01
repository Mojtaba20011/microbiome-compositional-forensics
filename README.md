# microbiome-compositional-forensics (`v2.0.0`)

![Python](https://img.shields.io/badge/Python-3.12-3776AB?logo=python&logoColor=white)
![R](https://img.shields.io/badge/R%2FBioconductor-4.4.3-276DC3?logo=r&logoColor=white)
[![CI](https://github.com/Mojtaba20011/microbiome-compositional-forensics/actions/workflows/ci.yml/badge.svg)](https://github.com/Mojtaba20011/microbiome-compositional-forensics/actions/workflows/ci.yml)
[![Live Report](https://img.shields.io/badge/Interactive%20Report-GitHub%20Pages-d5000d)](https://mojtaba20011.github.io/microbiome-compositional-forensics/)
![License](https://img.shields.io/badge/License-MIT-lightgrey)

## 1. Project Overview

Reproducible hybrid Python + R/Bioconductor auditing workflow for 16S rRNA microbiome studies (`v2.0.0`). It evaluates compositional differential abundance disagreement, rarefaction trade-offs, `PERMANOVA` location-versus-dispersion confounding, multi-center recruitment imbalance, and reagent/kitome contamination across three open-access benchmark cohorts, and also provides a configurable generic CLI (`src/run_pipeline.py --mode generic --config <yaml>`) for auditing external feature tables without editing source code.

> **Interactive Report:** [View the live HTML report on GitHub Pages](https://mojtaba20011.github.io/microbiome-compositional-forensics/) (local copy: [`results/report.html`](./results/report.html)).

### What This Workflow Delivers

- **Input and Confounding Forensics:** Exact byte-length and `SHA-256` manifest locking (`11` files, `11.84 MiB`), classic Mac `\r`-only and trailing-tab normalization, sentinel-zero anthropometric coercion, `Site x dx` confounding tests, and `VIF` rank verification.
- **Beta-Diversity and Dispersion Audit:** Pre-specified primary distance (`Aitchison_Genus`) plus 4 sensitivity distances evaluated across unadjusted, marginal, and covariate-adjusted Site-blocked `vegan::adonis2` models, paired with global, pairwise, and within-Site `betadisper`.
- **Parity-Matched DA and Null Calibration:** Ten workflows on the exact `115`-genus universe (`ANCOM-BC2`, `ALDEx2`, `LinDA`, `CLR-OLS`, `CLR-HC3`, `TSS`, author subsampled+filtered `Common 115` vs. `Active 87`, and equal-depth `Pure Rarefied 10,530`), pseudocount sensitivity (`0.1, 0.5, 1.0, CZM`), OLS diagnostics, Freedman-Lane residual permutations (`B = 500`), and parity-matched `Site`-stratified nulls (`B_fast = 500`, `B_heavy = 100`) with 95% confidence intervals.
- **Contamination Benchmarks and Generic Packaging:** Cohort B **Reference-based Proxy Benchmark** (Salter 2014 / HOMD), Cohort C mock dilution titration (`n = 1` blank, frequency mode only) with exact 95% Clopper-Pearson CIs, reusable `config.yaml` runner, `Dockerfile`, synthetic example cohort (`examples/synthetic_cohort/`), client docs (`docs/CLIENT_GUIDE.md`, `INPUT_FORMAT.md`, `METHODS.md`, `VALIDATION.md`, `TROUBLESHOOTING.md`), 5 publication figures (300-DPI PNG + vector SVG), and standalone HTML report.

## 2. Biological Question

When analyzing cross-sectional 16S rRNA amplicon tables from multi-center clinical cohorts and low-biomass studies, how strongly do **methodological artifacts** (recruitment confounding, heterogeneous group dispersion, zero-handling/pseudocount sensitivity, variable-depth subsampling, and reagent cross-talk) alter apparent disease-associated taxa compared with signals that remain internally stable across covariate-adjusted models and sensitivity perturbations?

## 3. Dataset

All 11 raw files (`12,418,494` bytes / `11.84 MiB`) are fetched deterministically via [`src/00_fetch_data.py`](./src/00_fetch_data.py) and locked in [`data/raw/manifest_sha256.json`](./data/raw/manifest_sha256.json):

| Cohort | Source Study | Samples & Features | Role & Key Constraint |
|---|---|---|---|
| **Cohort A** | Baxter et al. (2016), GLNE007 CRC 16S (`PMID 27056827`) | `490` unique patients (`488` complete cases after coercing sentinel-zero `BMI` in patient `2495653` and missing `BMI` in `2611670`); `9,467` OTUs collapsed to `308` genera (`115` at `>= 10%` prevalence; `87` active in author subsampled+filtered file with depth `6,344–9,988`) | Primary DA, beta-diversity, and internal robustness audit; **no extraction blanks or batch/flowcell IDs** |
| **Cohort B** | Davis et al. (2018) / Proctor et al. (2018), Oral 16S (`PMID 30558773`, `29445129`) | `767` raw ASV samples (`569` clean `plate + R00` libraries: `539` biological, `30` blanks, `6` plates; `1,951` taxa) | **Reference-based Proxy Benchmark** against Salter (2014) and HOMD lists (`74.06%` ASVs in `Both`/`Neither`) |
| **Cohort C** | Karstens et al. (2019), ZymoBIOMICS Mock Dilution (`PMID 31164453`) | 9-step serial dilution (`D0` `138.8 ng/uL` to `D8` `13.8 ng/uL`) + `1` extraction blank (`10.5 ng/uL`); `946` ASVs in dilutions vs. `9` exact mock ASVs | Low-biomass titration and frequency-mode `decontam` benchmark; **`n = 1` blank** (prevalence mode unavailable) |

## 4. Methodology

```mermaid
flowchart LR
    A["00_fetch_data.py\n11 Files (11.84 MiB)\nSHA-256 Lock"] --> B["00b_stage0_5_env_and_inspect.py\nRData Export + Preflight"]
    B --> C["01_metadata_forensics.py\nCR Fix, BMI=0 Sentinel\nSite x dx (V=0.3944)"]
    C --> D["02_beta_diversity_and_dispersion.R\nadonis2 (incl. blocks=Site)\nGlobal/Pairwise/Within-Site betadisper"]
    C --> E["03_compositional_da_and_nulls.R\n10 Workflows + HC3 + LinDA\nFreedman-Lane (500) + Parity Null (100)"]
    C --> F["04_decontam_kitome_audit.R\nCohort B Proxy + Cohort C Mock\n95% Clopper-Pearson CIs"]
    D --> G["05_hypothesis_audit_and_figures.py\nFDR Internal Robustness\n5 PNG+SVG Figures"]
    E --> G
    F --> G
    G --> H["06_build_report.py\nkey_metrics.json + HTML"]
```

Detailed equations, model specifications, and tier rules are documented in [`docs/METHODS.md`](./docs/METHODS.md), [`docs/VALIDATION.md`](./docs/VALIDATION.md), and [`docs/STUDY_DESIGN.md`](./docs/STUDY_DESIGN.md).

## 5. Tools & Technologies

- **Python `3.12.16`:** `pandas`, `numpy`, `scipy`, `statsmodels`, `scikit-learn`, `matplotlib`, `PyYAML==6.0.5`, `pytest`, `ruff` (pinned in [`requirements.txt`](./requirements.txt); shared compositional helpers in [`src/microbiome_utils.py`](./src/microbiome_utils.py)).
- **R / Bioconductor `4.4.3`:** `ANCOMBC 2.8.0`, `ALDEx2 1.38.0`, `vegan 2.7.5`, `permute 0.9-10`, `decontam 1.26.0`, `phyloseq 1.50.0`, `sandwich 3.1-3`, `zCompositions 1.6.2`, `foreach`, `doParallel` (pinned in [`environment.yml`](./environment.yml); `MaAsLin2` intentionally omitted due to bioconda `biobase` conflict under `r-base=4.4`).
- **Portability & CI:** Linux-native [`Dockerfile`](./Dockerfile), unified CLI ([`src/run_pipeline.py`](./src/run_pipeline.py)), input validator ([`src/validate_inputs.py`](./src/validate_inputs.py)), GitHub Actions (`ruff`, `py_compile`, `pytest -v tests/`, `reconcile_numbers.py --verify-lock`), and GitHub Pages report deployment.

## 6. Results

### Beta-Diversity & Dispersion (`n = 488`, `999` permutations)

| Distance | Role | Unadj. `dx` p | Site-Blocked Adj. `dx` p (`R²`) | `betadisper` `dx` p (`Ca-N` p) |
|---|---|---:|---:|---:|
| **`Aitchison_Genus`** | **Primary** | `0.001` | **`0.001` (`0.0094`)** | **`0.001` (`0.001`)** |
| `BrayCurtis_Genus_Raw` | Sensitivity | `0.049` | `0.175` (`0.0059`) | `0.003` (`0.001`) |
| `BrayCurtis_Genus_Subsampled` | Sensitivity | `0.067` | `0.195` (`0.0058`) | `0.004` (`0.002`) |
| `Jaccard_Genus_Raw` | Sensitivity | `0.001` | `0.002` (`0.0082`) | `0.412` (`0.254`) |
| `Aitchison_OTU_Sensitivity` | Sensitivity | `0.001` | `0.009` (`0.0071`) | `0.108` (`0.093`) |

Within-Site `betadisper` on `Aitchison_Genus` showed elevated dispersion in cancer across all four clinical centers (`Dana Farber p = 0.012`, `Toronto p = 0.007`, `MD Anderson p = 0.125`, `U Michigan p = 0.182`), indicating that dispersion heterogeneity is not solely a pooled-site artifact.

### Parity-Matched DA & Null Calibration (`115` Genera, `n = 488`)

Both observed and null runs used identical settings (`ANCOM-BC2`: `struc_zero = TRUE, neg_lb = TRUE, pseudo_sens = TRUE`; `ALDEx2`: `mc.samples = 128`). Cancer-vs-normal pairwise Jaccard overlap across core methods ranged from `0.4000` to `0.7273`.

| Method | Null Scheme | `B` | Med FP | FWER `[95% CI]` | Mean FPR `p<0.05` `[95% CI]` |
|---|---|---:|---:|---:|---:|
| `ANCOMBC2_Adjusted` (raw) | `site_stratified` | `100` | `5` | `0.98 [0.93, 1.00]` | `0.1375 [0.1307, 0.1443]` |
| `ANCOMBC2_Adjusted` (`passed_ss`) | `site_stratified` | `100` | `0` | **`0.31 [0.22, 0.41]`** | `0.0124 [0.0100, 0.0149]` |
| `ALDEx2_GLM_Adjusted` (`mc=128`) | `site_stratified` | `100` | `0` | **`0.00 [0.00, 0.04]`** | `0.0168 [0.0138, 0.0197]` |
| `CLR_OLS_Adjusted` | `freedman_lane_within_site` | `500` | `0` | `0.06 [0.04, 0.09]` | `0.0503 [0.0477, 0.0529]` |
| `CLR_OLS_Adjusted_HC3` | `freedman_lane_within_site` | `500` | `0` | `0.06 [0.04, 0.08]` | `0.0471 [0.0446, 0.0496]` |
| `LinDA_Adjusted` | `freedman_lane_within_site` | `500` | `0` | `0.08 [0.06, 0.11]` | `0.0574 [0.0545, 0.0604]` |
| `Pure_Rarefied_Wilcoxon` (`10,530`) | `site_stratified` | `500` | `0` | `0.05 [0.03, 0.07]` | `0.0518 [0.0494, 0.0543]` |
| `Rarefied_Wilcoxon` (`Common 115` / `Active 87`) | `site_stratified` | `500` | `0` / `0` | `0.03` / `0.04` | `0.0400` / `0.0529` |

*(OLS diagnostics: Breusch-Pagan flagged `16/115` genera, Shapiro-Wilk flagged `111/115`, median `SE_HC3 / SE_OLS = 1.0137`, and OLS vs. HC3 agreed on `114/115` genera at `FDR < 0.05`. Pseudocount sensitivity across `0.1, 0.5, 1.0, CZM` yielded Spearman `rho = 0.9873–0.9963` and Jaccard `0.7778–0.9000` vs. `0.5`.)*

### Four-Tier Internal Robustness Verdicts (`18` Union CRC Genera, Within-Cohort Only)

- **`ROBUST` (Internal, `4/18`):** `Peptostreptococcus` (`LFC = +2.777`, `q = 4.14e-10`), `Porphyromonas` (`+2.532`, `2.16e-09`), `Parvimonas` (`+1.918`, `1.94e-06`), `Fusobacterium` (`+1.530`, `2.94e-04`). Each passed `100%` of applicable CLR perturbations at **`FDR q < 0.05`**, **`4/4` parity-matched `ANCOM-BC2 LOSO` (`q < 0.05 & passed_ss`)**, and **`OTU-level Concordance (q < 0.05)`**.
- **`CONTEXT_OR_PROXY_DEPENDENT` (`2/18`):** `Anaerococcus`, `Betaproteobacteria_unclassified`.
- **`FRAGILE` (`3/18`):** `Pasteurellaceae_unclassified`, `Lachnospiraceae_unclassified`, `Rothia`.
- **`ARTIFACT_OR_CONFOUNDED` (`9/18`):** `Succiniclasticum`, `Alloprevotella`, `Sutterella` (all three `ANCOM-BC2 LOSO q05+ss = 0/4`), `Gemella`, `Anaerostipes`, `Methylobacterium`, `Subdoligranulum`, `Mogibacterium`, `Peptococcus`.
- **Stage-model non-linearity:** Nested F-test comparing linear ordinal `0..4` coding vs. 5-level categorical `Dx_Bin` detected non-linearity in `7/18` candidate genera at `p < 0.05` (`4/18` at `FDR < 0.05`).

![Stage 3 DA disagreement and parity-matched null calibration](results/figures/fig03_compositional_da_and_nulls.png)

![Stage 4 proxy reference and mock titration benchmarks](results/figures/fig04_decontam_kitome_benchmark.png)

## 7. Limitations

### Computational Data-Audit Limitations
- **No extraction blanks or batch IDs in Baxter GLNE007 (Cohort A):** Reagent/kitome contamination and within-site plate/flowcell effects cannot be directly tested inside the CRC cohort.
- **No raw FASTQ reads:** Only processed OTU/ASV count tables are audited; primer trimming, chimera filtering, and host-read depletion cannot be re-executed.
- **Proxy reference limitation (Cohort B):** Salter (2014) and HOMD are reference proxy lists (`74.06%` of ASVs fall into `Both` or `Neither`), so agreement metrics are not true sample-level sensitivity or specificity.
- **Single extraction blank (Cohort C):** With `n = 1` blank, prevalence-mode `decontam` cannot be evaluated on Cohort C; frequency-mode recall (`0.0363–0.2625` at `n = 9`) and specificity CIs (`[0.664, 1.000]`) reflect small sample size.
- **Residual null inflation under `ANCOM-BC2 passed_ss`:** Enforcing `passed_ss` substantially lowers null discoveries (median `5 -> 0`, mean `5.21 -> 0.36`), but retains a residual FWER of `0.31 [0.22, 0.41]` under `B = 100`.
- **Unobserved lifestyle/clinical covariates:** Diet, stool consistency (Bristol score), bowel transit time, and detailed antibiotic timing are absent from public metadata.

### Separation of Computational Audit from Biological / Clinical Conclusions
- This workflow is a **statistical and methodological audit (Research Use Only)**, not a clinical diagnostic tool.
- **Internal robustness is not external validation:** All `18` candidate verdicts and `OTU-level Concordance` checks come from a single cohort (`n = 488`); independent external cohort validation (e.g., Zeller/Wirbel shotgun metagenomics) is not executed here.
- **No causal or mechanistic claim:** Cross-sectional stool 16S OTU data cannot establish causality, strain-level identity, or functional gene pathways (`fadA`, `bft`, butyrate synthesis).

## 8. Reproducibility

- Exact raw data integrity is locked in [`data/raw/manifest_sha256.json`](./data/raw/manifest_sha256.json) (`src/00_fetch_data.py --verify-only`).
- Python dependencies are pinned in [`requirements.txt`](./requirements.txt); R/Bioconductor packages are pinned in [`environment.yml`](./environment.yml) and logged in [`results/audits/r_session_info.txt`](./results/audits/r_session_info.txt).
- All random seeds (`42` main, `142` permutation list, `1000+b` worker seeds) and parameter parity flags (`observed_null_param_parity: true`) are recorded in `results/tables/stage3_da_summary.json` and `results/tables/key_metrics.json`.
- Audit-Runs-LAST SHA-256 verification across tracked files is enforced in CI via `python src/reconcile_numbers.py --verify-lock`.
- A Linux-native [`Dockerfile`](./Dockerfile) removes any dependency on Windows or WSL2.

## 9. How to Run

### A. Reproduce the Full 3-Cohort Benchmark (Windows + WSL2 or Native Linux)
```powershell
uv venv --python 3.12 .venv
uv pip install --python .venv\Scripts\python.exe -r requirements.txt
.venv\Scripts\python.exe src\00_fetch_data.py --verify-only
.venv\Scripts\python.exe src\run_pipeline.py --mode benchmark --b-fast 500 --b-heavy 100
.venv\Scripts\pytest.exe -v tests/
.venv\Scripts\python.exe src\reconcile_numbers.py --verify-lock
```

### B. Run the Generic Pipeline on Your Own Dataset (No Code Edits)
```powershell
.venv\Scripts\python.exe src\run_pipeline.py `
  --mode generic `
  --config examples\synthetic_cohort\config.yaml `
  --out-dir results\demo_generic_audit
```

### C. Run via Docker (Linux-Native)
```bash
docker build -t microbiome-forensics:2.0 .
docker run --rm -v "$(pwd)/results:/app/results" microbiome-forensics:2.0 \
  --mode generic --config examples/synthetic_cohort/config.yaml --out-dir results/demo_generic_audit
```

## License

Code is released under the [MIT License](LICENSE). Underlying public datasets remain credited to Baxter et al. (2016), Davis et al. (2018), Proctor et al. (2018), and Karstens et al. (2019).
