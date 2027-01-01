# Client Guide & Service Scope

This workflow audits 16S rRNA amplicon count tables for compositional differential abundance disagreement, multi-center confounding, location-versus-dispersion ambiguity, and reagent/kitome contamination.

## What You Can Order

| Service Module | Required Inputs | Optional Inputs | Primary Deliverables |
|---|---|---|---|
| **1. Input & Confounding Forensics** | `feature_table.tsv`, `metadata.tsv` | `taxonomy.tsv` | Schema/depth QC ledger, `Site x Condition` confounding (`Cramer's V`), VIF rank check, Aitchison PCA drivers |
| **2. Beta-Diversity & Dispersion Audit** | `feature_table.tsv`, `metadata.tsv` | `site` / `batch` column | `adonis2` (unadjusted, marginal, site-blocked adjusted), global + within-site `betadisper` with pairwise p-values |
| **3. Compositional DA & Null Calibration** | `feature_table.tsv`, `metadata.tsv` | `covariates` | Multi-method comparison (`ANCOM-BC2`, `ALDEx2`, `LinDA`, `CLR-OLS`, `CLR-HC3`, `TSS`, `Rarefied`), Freedman-Lane + stratified nulls with 95% CIs, pseudocount sensitivity |
| **4. Contamination / Kitome Audit** | `feature_table.tsv`, `metadata.tsv`, **`is_blank` controls (recommended `>= 5` blanks)** | `dna_concentration` | `decontam` frequency/prevalence/combined triage, read-share removal, proxy-list agreement with 95% CIs |
| **5. Internal Perturbation Audit** | Same as Module 3 | Multi-tier clinical stage, `taxonomy` / OTU table | Leave-one-site-out (`LOSO`), outlier/antibiotic exclusions, ordinal vs. categorical tests, `OTU-level Concordance`, 4-tier internal robustness table |

## Hard Prerequisites & Limitations

- **No extraction blanks = no direct kitome proof.** If your study lacks negative extraction blanks, Module 4 cannot run prevalence-based decontamination.
- **Single blank (`n = 1`) limits prevalence mode.** Only frequency-based DNA concentration screening can be assessed, and sensitivity/recall remain bounded by sample size.
- **Processed tables vs. raw FASTQ.** This pipeline audits count tables (`OTU`/`ASV`). It cannot re-audit primer trimming, chimera removal, or host-read filtering without raw FASTQ files.
- **Research Use Only.** Outputs are statistical methodology audits, not clinical diagnostics or causal biomarker claims.
