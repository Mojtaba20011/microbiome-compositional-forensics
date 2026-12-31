# Stage 02/05 Hypothesis Audit & Perturbation Report (`v3.0`)

- **Generated (UTC):** `2026-12-31T07:11:39.819994+00:00`
- **Candidate Verdict Counts (18 union CRC genera):** `{'ARTIFACT_OR_CONFOUNDED': 9, 'ROBUST': 4, 'FRAGILE': 3, 'CONTEXT_OR_PROXY_DEPENDENT': 2}`

## Headline Hypotheses (`H1`-`H4`)
| ID | Hypothesis | Verdict | Evidence |
|---|---|---|---|
| **H1** | Compositional DA disagreement & ANCOM-BC2 passed_ss null rescue | `ROBUST` | ANCOM-BC2 raw q<0.05 yielded median 5 false positives (mean 4.60, FPR=0.1322) under Site-stratified null vs. median 0 (mean 0.45, max 2, 7/20 runs >=1 FP) with passed_ss; adenoma hits dropped 7->0. |
| **H2** | Beta-diversity Site confounding & Anna Karenina dispersion trap | `ROBUST` | Bray-Curtis raw dx shifted from p=0.049 (unadjusted) to p=0.074 (adjusted margin) with significant dispersion heterogeneity (betadisper p=0.003). |
| **H3** | decontam high-specificity kitome triage & naive blank-subtraction cross-talk trap | `ROBUST` | Cohort B pooled modes removed 12.79%-15.76% of Salter reads with 0/82 HOMD FP; Cohort C decontam removed 0/9 mock ASVs vs. 3/9 destroyed by naive blank subtraction (caveat: low recall 0.036-0.263 at n=9). |
| **H4** | CRC biomarker perturbation stability (18 union genera, P1-P5) | `CONTEXT_OR_PROXY_DEPENDENT` | Counts: {'ARTIFACT_OR_CONFOUNDED': 9, 'ROBUST': 4, 'FRAGILE': 3, 'CONTEXT_OR_PROXY_DEPENDENT': 2}. Core oral-origin pathobionts (e.g., Peptostreptococcus, Porphyromonas, Parvimonas, Fusobacterium) dominate robust calls; HRN vs Normal FDR<0.05 = 0. |

## 18 Union Cancer-vs-Normal Candidate Genera
| Taxon | ANCOM-BC2 LFC | q-val | `passed_ss` | Methods (`/6`) | CLR Perts | ANCOM LOSO | OTU Rep | Verdict |
|---|---:|---:|:---:|:---:|:---:|:---:|:---:|---|
| `Succiniclasticum` | `1.487` | `1.71e-03` | `False` | `0` | `0/10` | `4/4` | `False` | `ARTIFACT_OR_CONFOUNDED` |
| `Alloprevotella` | `1.132` | `2.53e-02` | `False` | `0` | `3/11` | `4/4` | `False` | `ARTIFACT_OR_CONFOUNDED` |
| `Sutterella` | `-1.044` | `3.07e-02` | `False` | `0` | `0/11` | `4/4` | `False` | `ARTIFACT_OR_CONFOUNDED` |
| `Gemella` | `0.713` | `1.98e-01` | `False` | `1` | `8/11` | `1/4` | `False` | `ARTIFACT_OR_CONFOUNDED` |
| `Anaerostipes` | `-0.408` | `6.70e-01` | `False` | `1` | `5/11` | `0/4` | `False` | `ARTIFACT_OR_CONFOUNDED` |
| `Methylobacterium` | `-0.374` | `7.46e-01` | `False` | `1` | `8/11` | `0/4` | `False` | `ARTIFACT_OR_CONFOUNDED` |
| `Subdoligranulum` | `-0.394` | `7.46e-01` | `False` | `1` | `8/10` | `0/4` | `False` | `ARTIFACT_OR_CONFOUNDED` |
| `Mogibacterium` | `0.055` | `9.77e-01` | `True` | `1` | `2/11` | `0/4` | `False` | `ARTIFACT_OR_CONFOUNDED` |
| `Peptococcus` | `0.037` | `9.79e-01` | `False` | `1` | `2/10` | `0/4` | `False` | `ARTIFACT_OR_CONFOUNDED` |
| `Anaerococcus` | `0.734` | `2.44e-01` | `True` | `3` | `9/10` | `1/4` | `True` | `CONTEXT_OR_PROXY_DEPENDENT` |
| `Betaproteobacteria_unclassified` | `-0.365` | `7.56e-01` | `False` | `2` | `9/11` | `1/4` | `False` | `CONTEXT_OR_PROXY_DEPENDENT` |
| `Pasteurellaceae_unclassified` | `-1.145` | `9.19e-03` | `True` | `5` | `11/11` | `4/4` | `True` | `FRAGILE` |
| `Lachnospiraceae_unclassified` | `-0.398` | `4.58e-01` | `False` | `5` | `11/11` | `1/4` | `False` | `FRAGILE` |
| `Rothia` | `-0.276` | `7.99e-01` | `False` | `2` | `11/11` | `0/4` | `False` | `FRAGILE` |
| `Peptostreptococcus` | `2.777` | `4.14e-10` | `True` | `6` | `10/10` | `4/4` | `True` | `ROBUST` |
| `Porphyromonas` | `2.532` | `2.16e-09` | `True` | `6` | `11/11` | `4/4` | `True` | `ROBUST` |
| `Parvimonas` | `1.918` | `1.94e-06` | `True` | `6` | `11/11` | `4/4` | `True` | `ROBUST` |
| `Fusobacterium` | `1.530` | `2.94e-04` | `True` | `6` | `11/11` | `4/4` | `True` | `ROBUST` |

## Untested Space
- Mechanistic causality between oral-origin pathobionts and colorectal carcinogenesis cannot be established from cross-sectional stool 16S data.
- External independent CRC cohort validation (e.g., Zeller/Wirbel shotgun metagenomics) is not executed in this repository.
- Strain-level resolution and functional metabolic pathways (e.g., fadA, bft toxins, butyrate synthesis) are unobservable from V4 16S OTU tables.
- Optimal recall of decontam frequency mode in high-diversity clinical low-biomass samples requires larger sample sizes than the n = 9 Karstens titration.
