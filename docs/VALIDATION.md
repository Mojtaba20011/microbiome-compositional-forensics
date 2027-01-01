# Validation Criteria & Four-Tier Internal Robustness Rubric

All 18 union cancer-vs-normal candidate genera (`FDR < 0.05` in at least one of the 6 core Stage 3 methods) are evaluated under **within-cohort internal sensitivity analysis**. These tiers do **not** constitute independent external validation.

## Exact Tier Assignment Logic (`src/05_hypothesis_audit_and_figures.py`)

| Internal Robustness Tier | Exact Criteria |
|---|---|
| **`ROBUST`** (Internal) | Passes **all** of: `ANCOM-BC2 (q < 0.05 & passed_ss)`, `ALDEx2 (q < 0.05)`, `CLR_OLS_Adjusted (q < 0.05)`, **100%** of applicable core CLR perturbations at **`FDR q < 0.05`** (same sign), **4/4** `ANCOM-BC2 LOSO` folds at **`q < 0.05 & passed_ss == TRUE`** (same sign), and **`OTU-level Concordance (q < 0.05, same sign)`**. |
| **`CONTEXT_OR_PROXY_DEPENDENT`** | Adjusted CLR is significant (`q < 0.05`), but loses significance (`p >= 0.05`) in at least one `LOSO` site fold (single-site leverage) or correlates significantly with the `FIT` bleeding proxy within cancer (`q < 0.05`). |
| **`FRAGILE`** | Consistent direction across 4/4 CLR `LOSO` folds (`p < 0.05` descriptive), but fails strict multi-method FDR consensus (`ALDEx2`, `ANCOM-BC2 passed_ss`, `100% CLR q < 0.05`, `4/4 ANCOM-BC2 LOSO q < 0.05 & passed_ss`, or `OTU-level Concordance`). |
| **`ARTIFACT_OR_CONFOUNDED`** | Either fails `ANCOM-BC2 passed_ss` with 0 other adjusted methods significant, or is significant only in unadjusted / single naive methods and collapses under covariate adjustment. |

## Key Terminology Distinctions
- **`OTU-level Concordance` (NOT Independent Replication):** Tests whether a genus-level association aligns in sign and significance (`q < 0.05`) with its constituent raw OTUs within the **same** `488` patients.
- **`Reference-based Proxy Benchmark` (Cohort B):** Agreement with Salter (2014) / HOMD reference lists is reported separately from true sample-level sensitivity and specificity because `74.1%` of ASVs fall into `Both` or `Neither`.
- **Internal vs. External Validation:** External replication requires an independent CRC cohort (e.g., separate recruitment centers, wet-lab protocol, or shotgun metagenomics) and is explicitly outside the scope of this repository.
