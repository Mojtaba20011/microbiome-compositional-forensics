# Stage 01 Zero-Trust Metadata Forensics Report (`v3.0`)

- **Generated (UTC):** `2027-01-01T18:35:05.428901+00:00`
- **Severity Counts:** `BLOCKER = 0`, `MAJOR = 3`, `MINOR = 2`

## Cohort A: Baxter et al. (2016) GLNE007 CRC 16S
- `N = 490` unique patients (`n = 490` rows), complete core covariates `n = 488`, author subsample `n = 490`.
- Raw OTUs: `9467`, collapsed Genera: `308` (`>=10%` prevalence: `115`), reads conserved: `True`.
- Library depth: min `10,530`, median `32,510`, max `430,213` (author subsample: `6,344`–`9,988`).
- `Site x dx` confounding: Cramer's `V = 0.3944` (`p = 2.33e-30`).
- Design matrix (`dx + Site + Age + Gender + BMI`): `rank = 9/9`, max `VIF = 1.980`.
- QC flags (not dropped): `low_depth = 0`, `low_complexity = 13`, `pca_mad_gt5 = 0`.

## Cohort B: Davis et al. (2018) / Proctor et al. (2018) Oral 16S
- Raw: `767` samples × `2420` ASVs (`18,285,750` reads).
- Clean `plate` + `R00` (excl. `P1104C08703R00`): `569` samples (`30` negative controls, `6` plates).
- Reference DB genus overlap: `Salter = 125`, `HOMD = 22` out of `300` Davis genera.

## Cohort C: Karstens et al. (2019) ZymoBIOMICS Mock Dilution
- `10` samples × `1414` ASVs (`21` ASVs in 8 ZymoBIOMICS mock genera; `map.csv` match: `True`).

| Sample | Desc | DNA_conc | Reads | Observed ASVs | Mock Genus % |
|---|---|---:|---:|---:|---:|
| `Blank` | `Blank` | `10.5` | `189,779` | `665` | `3.78%` |
| `D0` | `Mock` | `138.8` | `251,419` | `18` | `96.82%` |
| `D1` | `Mock` | `109.2` | `172,915` | `20` | `97.80%` |
| `D2` | `Mock` | `105.8` | `250,861` | `114` | `95.91%` |
| `D3` | `Mock` | `60.6` | `247,581` | `172` | `93.31%` |
| `D4` | `Mock` | `34.9` | `216,341` | `262` | `87.21%` |
| `D5` | `Mock` | `22.6` | `136,081` | `312` | `71.11%` |
| `D6` | `Mock` | `20.0` | `128,053` | `381` | `35.44%` |
| `D7` | `Mock` | `11.4` | `41,071` | `147` | `45.15%` |
| `D8` | `Mock` | `13.8` | `40,927` | `193` | `20.93%` |

## Blind Spots & Stage 02 Handoff
- **Blind spots:**
  - No negative extraction blanks are provided in Baxter GLNE007 (Cohort A), so kitome contamination cannot be tested directly inside the CRC cohort.
  - Processed 16S OTU/ASV tables do not include raw FASTQ reads for re-verifying chimera filtering, primer trimming, or host-read depletion.
  - Baxter GLNE007 lacks sequencing batch/run/flowcell IDs beyond recruitment Site, so within-site technical plate effects remain unobservable.
  - Diet, bowel transit time, stool consistency (Bristol score), and detailed antibiotic timing are absent from Baxter GLNE007 public metadata.
  - Karstens mock dilution (Cohort C) contains n = 1 extraction blank, preventing prevalence-mode decontam testing on that cohort.
- **Counterfactual QC questions for Stage 02:**
  - How much does Site adjustment (adonis2 marginal + strata = Site + Leave-One-Site-Out) attenuate apparent dx variance explained and CRC genus calls in Baxter GLNE007?
  - Do beta-diversity differences between normal, adenoma, and cancer reflect centroid shifts or dispersion heterogeneity (Anna Karenina principle)?
  - How sensitive are CRC genus discoveries to excluding Abx == 1 (n = 5), low-depth/PCA-outlier samples, and splitting Normal vs High Risk Normal?
  - How strongly do ANCOM-BC2 passed_ss sensitivity filtering and Site-stratified permutation nulls shrink false discoveries relative to naive TSS/rarefied Wilcoxon?
  - At what DNA dilution step in Karstens (D0-D8) does kitome overtake true ZymoBIOMICS mock reads, and how well does decontam recover mock taxa without false removal?
