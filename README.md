# microbiome-compositional-forensics

![Python](https://img.shields.io/badge/Python-3.12-3776AB?logo=python&logoColor=white)
![R](https://img.shields.io/badge/R%2FBioconductor-4.4.3%20(WSL2)-276DC3?logo=r&logoColor=white)
[![CI](https://github.com/Mojtaba20011/microbiome-compositional-forensics/actions/workflows/ci.yml/badge.svg)](https://github.com/Mojtaba20011/microbiome-compositional-forensics/actions/workflows/ci.yml)
[![Live Report](https://img.shields.io/badge/Interactive%20Report-GitHub%20Pages-d5000d)](https://mojtaba20011.github.io/microbiome-compositional-forensics/)
![License](https://img.shields.io/badge/License-MIT-lightgrey)

Reproducible hybrid Python + R/Bioconductor auditing workflow for 16S rRNA microbiome studies (Volume 2, Chapter 17). It tests compositional differential abundance bias, rarefaction trade-offs, `PERMANOVA` location-versus-dispersion confounding, multi-center recruitment imbalance, and reagent/kitome contamination across three open-access benchmark cohorts.

> **Interactive Report:** [View the live HTML report on GitHub Pages](https://mojtaba20011.github.io/microbiome-compositional-forensics/) (local copy: [`results/report.html`](./results/report.html)).

## What This Workflow Delivers

- **Inputs (11 checksum-locked files, `11.84 MiB` total in `data/raw/manifest_sha256.json`):**
  - **Cohort A (`Baxter et al. 2016`, GLNE007 CRC 16S, `PMID 27056827`):** `490` unique patients (`488` complete cases after coercing `1` sentinel-zero `BMI` and `1` missing `BMI`), `9,467` raw OTUs collapsed to `308` genera (`115` at `>= 10%` prevalence), plus author subsampled counts (`87` non-zero genera in shared universe).
  - **Cohort B (`Davis et al. 2018` / `Proctor et al. 2018`, Oral 16S, `PMID 30558773`, `29445129`):** `767` raw DADA2 ASV samples (`569` clean `plate + R00` libraries: `539` biological, `30` blanks, `6` plates) benchmarked against external `Salter (2014)` and `HOMD` tables.
  - **Cohort C (`Karstens et al. 2019`, Mock Dilution, `PMID 31164453`):** 9-step 3-fold serial dilution (`D0` `138.8 ng/uL` to `D8` `13.8 ng/uL` plus `Blank` `10.5 ng/uL`) evaluated against `9` exact `ZymoBIOMICS` V4 ASVs.
- **QC and Audit Gates:** Stage 0 exact byte-length and `SHA-256` verification, classic Mac `\r`-only and trailing-tab normalization, sentinel-zero detection, `Site x dx` confounding and `VIF` rank checks, `vegan::adonis2(by = "margin")` + `betadisper`, `ANCOM-BC2` (`passed_ss`) and `ALDEx2` with `Site`-stratified permutation nulls, `decontam` ground-truth triage, and `P1`-`P5` perturbation verdicts.
- **Deliverables:** Modular Python + R scripts (`src/`, including shared compositional helpers in `src/microbiome_utils.py`), pinned `requirements.txt` and `environment.yml`, `results/audits/r_session_info.txt`, smoke tests (`tests/test_smoke.py`), five figures in **300-DPI PNG and vector SVG**, `results/tables/key_metrics.json`, and a standalone HTML report (`results/report.html`).

## Pipeline Architecture

```mermaid
flowchart LR
    A["00_fetch_data.py\n11 Files (11.84 MiB)\nSHA-256 Lock"] --> B["00b_stage0_5_env_and_inspect.py\nRData Export + Preflight\nPeak RSS 0.123 GiB"]
    B --> C["01_metadata_forensics.py\nCR Fix, BMI=0 Sentinel\nSite x dx (V=0.3944)"]
    C --> D["02_beta_diversity_and_dispersion.R\nvegan adonis2 + betadisper\n5 Distance Matrices"]
    C --> E["03_compositional_da_and_nulls.R\nANCOM-BC2 (passed_ss) + ALDEx2\nvs Naive TSS/Rarefied + Nulls"]
    C --> F["04_decontam_kitome_audit.R\nOral (Salter/HOMD)\nMock Dilution (D0-D8)"]
    D --> G["05_hypothesis_audit_and_figures.py\nP1-P5 Perturbations\n5 PNG+SVG Figures"]
    E --> G
    F --> G
    G --> H["06_build_report.py\nkey_metrics.json + HTML"]
```

## Visual Highlights

![PERMANOVA versus betadisper comparison across five distance matrices](results/figures/fig02_permanova_vs_betadisper.png)

![Cross-method DA comparison, Jaccard overlap, and Site-stratified null calibration](results/figures/fig03_compositional_da_and_nulls.png)

## Biological and Statistical Pitfalls Caught

| Pitfall / Hypothesis | Evidence Observed | Verdict |
|---|---|---|
| Recruitment confounding & sentinel zeros | `Site x dx` Cramer's `V = 0.3944` (`p = 2.33e-30`); bare `\r` separators in `metadata.tsv`; trailing-tab all-`NaN` columns in `.shared` files; patient `2495653` had `Height = Weight = BMI = 0.0` (`n = 488` complete cases) | Audited (Stage 01) |
| Unadjusted Bray-Curtis centroid trap (`H2`) | Raw Bray-Curtis `dx` shifted from `p = 0.049` (unadjusted) to `p = 0.074` (marginal adjusted), while `Site` held `R2 = 0.0100` (`p = 0.014`) and `betadisper` showed higher dispersion in cancer (`F = 6.867`, `p = 0.003`) | `ROBUST` |
| `ANCOM-BC2` pseudo-count null inflation (`H1`) | Under `Site`-stratified null (`B = 20`, `struc_zero = FALSE`), unscreened `ANCOM-BC2` produced median `5` false discoveries (`mean = 4.60`, `mean FPR = 0.1322`) vs. median `0` (`mean = 0.45`, `7/20` runs `>=1` FP) with `passed_ss`; all `7` adenoma hits failed `passed_ss` (`7 -> 0`) | `ROBUST` |
| Naive blank-subtraction cross-talk trap (`H3`) | Cohort B pooled `decontam` preserved `82/82` HOMD ASVs (`12.79%-15.76%` Salter reads removed). In Cohort C, `decontam` kept `9/9` mock ASVs (`0` FP; recall `0.0363-0.2625` at `n = 9`), whereas naive blank subtraction deleted `3/9` true mock ASVs (`Specificity = 0.6667`) | `ROBUST` |
| CRC biomarker fragility (`H4`) | Across `18` union cancer-vs-normal genera (`P1`-`P5`, `4x LOSO`, `OTU` concordance), `4` are `ROBUST` (`Peptostreptococcus`, `Porphyromonas`, `Parvimonas`, `Fusobacterium`), `2` `CONTEXT_OR_PROXY_DEPENDENT` (single-site LOSO leverage), `3` `FRAGILE`, and `9` `ARTIFACT_OR_CONFOUNDED` | `CONTEXT_OR_PROXY_DEPENDENT` |

## Key Results Summary

### Compositional DA & `Site`-Stratified Null Calibration (`n = 488`, `115` Genera)

| Method | Cancer `FDR < 0.05` | Adenoma `FDR < 0.05` | Null `B` | Null Med FP | Null Mean FPR (`p < 0.05`) |
|---|---:|---:|---:|---:|---:|
| `TSS_Wilcoxon_Naive` | `9` | `0` | `50` | `0` | `0.0558` |
| `Rarefied_Wilcoxon` | `8` | `0` | `50` | `0` | `0.0400` |
| `CLR_OLS_Unadjusted` | `11` | `0` | `50` | `0` | `0.0607` |
| `CLR_OLS_Adjusted` | `9` | `0` | `50` | `0` | `0.0438` |
| `ALDEx2_GLM_Adjusted` | `5` | `0` | `20` | `0` | `0.0191` |
| `ANCOMBC2_Adjusted` (raw / `passed_ss`) | `8` / `5` | `7` / `0` | `20` | `5` / `0` | `0.1322` (raw) |

*(Pairwise Jaccard overlap for cancer vs. normal ranges `0.3571` to `0.7000`; `ALDEx2` vs. `ANCOMBC2 passed_ss` = `0.6667`. Note: `Rarefied_Wilcoxon` pads `28/115` absent author-subsampled genera with zeros, giving an active 87-genus null FPR of `0.0529` vs. `0.0400` diluted; heavy null loop ran `ANCOM-BC2 struc_zero = FALSE` and `ALDEx2 mc.samples = 64`.)*

### Four-Tier Verdicts on 18 Union Cancer-vs-Normal Genera

- **`ROBUST` (`4/18`):** `Peptostreptococcus` (`LFC = +2.777`, `q = 4.14e-10`), `Porphyromonas` (`+2.532`, `2.16e-09`), `Parvimonas` (`+1.918`, `1.94e-06`), `Fusobacterium` (`+1.530`, `2.94e-04`).
- **`CONTEXT_OR_PROXY_DEPENDENT` (`2/18`):** `Betaproteobacteria_unclassified` (drops on `-DF`), `Anaerococcus` (drops on `-MDA`).
- **`FRAGILE` (`3/18`):** `Pasteurellaceae_unclassified` (`5/6` methods, `4/4` LOSO, `ALDEx2 q = 0.075`), `Lachnospiraceae_unclassified`, `Rothia`.
- **`ARTIFACT_OR_CONFOUNDED` (`9/18`):** `Succiniclasticum`, `Alloprevotella`, `Sutterella` (failed `passed_ss`), `Gemella`, `Anaerostipes`, `Methylobacterium`, `Subdoligranulum`, `Mogibacterium`, `Peptococcus`.

## Limitations and Untested Space

- No negative extraction blanks are provided in Baxter GLNE007 (Cohort A), so kitome contamination cannot be tested directly inside the CRC cohort.
- Processed 16S OTU/ASV tables do not include raw FASTQ reads for re-verifying chimera filtering, primer trimming, or host-read depletion.
- Baxter GLNE007 lacks sequencing batch/run/flowcell IDs beyond recruitment `Site`, so within-site technical plate effects remain unobservable.
- Diet, bowel transit time, stool consistency (Bristol score), and detailed antibiotic timing are absent from Baxter GLNE007 public metadata.
- Karstens mock dilution (Cohort C) contains `n = 1` extraction blank, preventing prevalence-mode `decontam` testing on that cohort.
- Mechanistic causality between oral-origin pathobionts and colorectal carcinogenesis cannot be established from cross-sectional stool 16S data.
- External independent CRC cohort validation (e.g., Zeller/Wirbel shotgun metagenomics) is not executed in this repository.
- Strain-level resolution and functional metabolic pathways (e.g., `fadA`, `bft` toxins, butyrate synthesis) are unobservable from V4 16S OTU tables.
- Optimal recall of `decontam` frequency mode in high-diversity clinical low-biomass samples requires larger sample sizes than the `n = 9` Karstens titration.

## Reproduce Locally

```powershell
# 1. Windows Python 3.12 environment
uv venv --python 3.12 .venv
uv pip install --python .venv\Scripts\python.exe -r requirements.txt

# 2. WSL2 Ubuntu-24.04 R/Bioconductor environment (micromamba)
# micromamba create -y -f environment.yml   (note: Maaslin2 omitted due to r-base=4.4 biobase conflict; r-cvxr pinned to 1.0_15)

# 3. Run pipeline end-to-end
.venv\Scripts\python.exe src\00_fetch_data.py
.venv\Scripts\python.exe src\00_fetch_data.py --verify-only
.venv\Scripts\python.exe src\00b_stage0_5_env_and_inspect.py
.venv\Scripts\python.exe src\01_metadata_forensics.py
wsl -d Ubuntu-24.04 -- micromamba run -n microbiome-r Rscript src/02_beta_diversity_and_dispersion.R --repo-root .
wsl -d Ubuntu-24.04 -- micromamba run -n microbiome-r Rscript src/03_compositional_da_and_nulls.R --repo-root .
wsl -d Ubuntu-24.04 -- micromamba run -n microbiome-r Rscript src/04_decontam_kitome_audit.R --repo-root .
wsl -d Ubuntu-24.04 -- micromamba run -n microbiome-r Rscript src/05b_perturbation_battery.R --repo-root .
.venv\Scripts\python.exe src\05_hypothesis_audit_and_figures.py
.venv\Scripts\python.exe src\06_build_report.py
.venv\Scripts\pytest.exe -q tests\test_smoke.py
.venv\Scripts\python.exe src\reconcile_numbers.py --verify-lock
```

## License

Code is released under the [MIT License](LICENSE). Underlying datasets remain credited to Baxter et al. (2016), Davis et al. (2018), Proctor et al. (2018), and Karstens et al. (2019).
