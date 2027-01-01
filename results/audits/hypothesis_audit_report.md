# Stage 02/05 Hypothesis Audit & Internal Robustness Report (`v3.0`)

- **Generated (UTC):** `2027-01-01T21:25:20.047534+00:00`
- **Internal Robustness Counts (18 union CRC genera):** `{'ARTIFACT_OR_CONFOUNDED': 9, 'ROBUST': 4, 'FRAGILE': 3, 'CONTEXT_OR_PROXY_DEPENDENT': 2}`

## Headline Hypotheses (`H1`-`H4`)
| ID | Hypothesis | Verdict | Evidence |
|---|---|---|---|
| **H1** | Compositional DA disagreement & ANCOM-BC2 passed_ss null reduction (parity-matched) | `CONTEXT_OR_PROXY_DEPENDENT` | With 100% observed/null parameter parity (B_heavy=100), unscreened ANCOM-BC2 yielded median 5 FP (mean 5.21, FPR=0.1375 [95% CI 0.1307-0.1443], FWER=0.98); passed_ss reduced median FP to 0 (mean 0.36, FWER=0.31 [95% CI 0.22-0.41], adenoma 7->0), vs. ALDEx2 FWER=0.00 [CI 0.00-0.04]. passed_ss substantially mitigates but does not eliminate residual null FP. |
| **H2** | Beta-diversity Site confounding & dispersion heterogeneity | `ROBUST` | Primary Aitchison_Genus dx remained p=0.001 (adjusted Site-blocked) with dispersion p=0.001; raw Bray-Curtis dx shifted from p=0.049 (unadjusted) to p=0.074 (marginal adjusted) and p=0.175 (Site-blocked adjusted), with betadisper p=0.003. |
| **H3** | decontam proxy-benchmark preservation & low-biomass blank-subtraction cross-talk | `CONTEXT_OR_PROXY_DEPENDENT` | Cohort B (Reference-based Proxy Benchmark, 74.1% ASVs in Both/Neither): pooled modes flagged 12.79%-15.76% of Salter-proxy reads with 0/82 HOMD-proxy ASVs flagged. Cohort C (n=1 blank, frequency-only): decontam removed max 0/9 mock ASVs (recall 0.0363-0.2625), vs. naive blank subtraction removing 3/9 mock ASVs (spec 95% CI [0.299, 0.925]). |
| **H4** | Internal robustness of CRC candidate genera (18 union, P1-P5, NOT external validation) | `CONTEXT_OR_PROXY_DEPENDENT` | Internal counts (strict FDR q<0.05 criteria): {'ARTIFACT_OR_CONFOUNDED': 9, 'ROBUST': 4, 'FRAGILE': 3, 'CONTEXT_OR_PROXY_DEPENDENT': 2}. Internal ROBUST (4): Peptostreptococcus, Porphyromonas, Parvimonas, Fusobacterium. HRN vs Normal FDR<0.05 = 0; Dx_Bin non-linearity F-test p<0.05 = 7/18. |

## 18 Union Cancer-vs-Normal Candidate Genera (Internal Within-Cohort Sensitivity)
| Taxon | ANCOM-BC2 LFC | q-val | `passed_ss` | Methods (`/6`) | CLR Perts (`q<0.05`) | CLR Perts (`p<0.05`) | ANCOM LOSO (`q+ss`) | OTU Conc. | Verdict |
|---|---:|---:|:---:|:---:|:---:|:---:|:---:|:---:|---|
| `Succiniclasticum` | `1.487` | `1.71e-03` | `False` | `0` | `0/10` | `0/10` | `0/4` | `False` | `ARTIFACT_OR_CONFOUNDED` |
| `Alloprevotella` | `1.132` | `2.53e-02` | `False` | `0` | `0/11` | `3/11` | `0/4` | `False` | `ARTIFACT_OR_CONFOUNDED` |
| `Sutterella` | `-1.044` | `3.07e-02` | `False` | `0` | `0/11` | `0/11` | `0/4` | `False` | `ARTIFACT_OR_CONFOUNDED` |
| `Gemella` | `0.713` | `1.98e-01` | `False` | `1` | `0/11` | `8/11` | `0/4` | `False` | `ARTIFACT_OR_CONFOUNDED` |
| `Anaerostipes` | `-0.408` | `6.70e-01` | `False` | `1` | `0/11` | `5/11` | `0/4` | `False` | `ARTIFACT_OR_CONFOUNDED` |
| `Methylobacterium` | `-0.374` | `7.46e-01` | `False` | `1` | `1/11` | `8/11` | `0/4` | `False` | `ARTIFACT_OR_CONFOUNDED` |
| `Subdoligranulum` | `-0.394` | `7.46e-01` | `False` | `1` | `0/10` | `8/10` | `0/4` | `False` | `ARTIFACT_OR_CONFOUNDED` |
| `Mogibacterium` | `0.055` | `9.77e-01` | `True` | `1` | `0/11` | `2/11` | `0/4` | `False` | `ARTIFACT_OR_CONFOUNDED` |
| `Peptococcus` | `0.037` | `9.79e-01` | `False` | `1` | `0/10` | `2/10` | `0/4` | `False` | `ARTIFACT_OR_CONFOUNDED` |
| `Anaerococcus` | `0.734` | `2.44e-01` | `True` | `3` | `9/10` | `9/10` | `0/4` | `True` | `CONTEXT_OR_PROXY_DEPENDENT` |
| `Betaproteobacteria_unclassified` | `-0.365` | `7.56e-01` | `False` | `2` | `6/11` | `9/11` | `0/4` | `False` | `CONTEXT_OR_PROXY_DEPENDENT` |
| `Pasteurellaceae_unclassified` | `-1.145` | `9.19e-03` | `True` | `5` | `8/11` | `11/11` | `2/4` | `True` | `FRAGILE` |
| `Lachnospiraceae_unclassified` | `-0.398` | `4.58e-01` | `False` | `5` | `9/11` | `11/11` | `0/4` | `False` | `FRAGILE` |
| `Rothia` | `-0.276` | `7.99e-01` | `False` | `2` | `4/11` | `11/11` | `0/4` | `False` | `FRAGILE` |
| `Peptostreptococcus` | `2.777` | `4.14e-10` | `True` | `6` | `10/10` | `10/10` | `4/4` | `True` | `ROBUST` |
| `Porphyromonas` | `2.532` | `2.16e-09` | `True` | `6` | `11/11` | `11/11` | `4/4` | `True` | `ROBUST` |
| `Parvimonas` | `1.918` | `1.94e-06` | `True` | `6` | `11/11` | `11/11` | `4/4` | `True` | `ROBUST` |
| `Fusobacterium` | `1.530` | `2.94e-04` | `True` | `6` | `11/11` | `11/11` | `4/4` | `True` | `ROBUST` |

## Untested Space
- Mechanistic causality between oral-origin pathobionts and colorectal carcinogenesis cannot be established from cross-sectional stool 16S data.
- External independent CRC cohort validation (e.g., Zeller/Wirbel shotgun metagenomics) is not executed in this repository; all robustness tiers reflect internal within-cohort sensitivity only.
- Cohort B uses Salter (2014) and HOMD reference lists as proxy benchmarks rather than sample-level ground truth.
- Strain-level resolution and functional metabolic pathways (e.g., fadA, bft toxins, butyrate synthesis) are unobservable from V4 16S OTU tables.
- Cohort C contains only n = 1 extraction blank (prevalence mode unavailable) and n = 9 dilution samples, limiting statistical power for low-abundance contaminant recall.
