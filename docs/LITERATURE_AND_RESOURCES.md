# Literature & Primary Methodological Resources

All PubMed IDs (`PMID`) and DOIs listed below were verified against primary bibliographic records before project kickoff.

## Benchmark Cohorts

| Role | Citation | Identifiers |
|---|---|---|
| Cohort A (GLNE007 CRC 16S) | Baxter NT, Ruffin MT 4th, Rogers MAM, Schloss PD. *Microbiota-based model improves the sensitivity of fecal immunochemical test for detecting colonic lesions.* *Genome Medicine* 2016; 8:37. | `PMID 27056827` · [`DOI 10.1186/s13073-016-0290-3`](https://doi.org/10.1186/s13073-016-0290-3) · SRA `SRP062005` |
| Cohort B (Decontam manuscript) | Davis NM, Proctor DM, Holmes SP, Relman DA, Callahan BJ. *Simple statistical identification and removal of contaminant sequences in marker-gene and metagenomics data.* *Microbiome* 2018; 6:226. | `PMID 30558773` · `PMCID PMC6298009` · [`DOI 10.1186/s40168-018-0605-2`](https://doi.org/10.1186/s40168-018-0605-2) |
| Cohort B (Primary oral study) | Proctor DM, Fukuyama JA, Loomer PM, Armitage GC, Lee SA, Davis NM, Ryder MI, Holmes SP, Relman DA. *A spatial gradient of bacterial diversity in the human oral cavity shaped by salivary flow.* *Nature Communications* 2018; 9:681. | `PMID 29445129` · `PMCID PMC5814429` · [`DOI 10.1038/s41467-018-02900-1`](https://doi.org/10.1038/s41467-018-02900-1) |
| Cohort C (Mock dilution series) | Karstens L, Asquith M, Davin S, Fair D, Gregory WT, Wolfe AJ, Braun J, McWeeney S. *Controlling for Contaminants in Low-Biomass 16S rRNA Gene Sequencing Experiments.* *mSystems* 2019; 4(4):e00290-19. | `PMID 31164453` · [`DOI 10.1128/mSystems.00290-19`](https://doi.org/10.1128/mSystems.00290-19) · SRA `SRP155048` |

## Core Statistical & Compositional Methods

| Topic | Citation | Identifiers |
|---|---|---|
| `ANCOM-BC2` & pseudo-count sensitivity | Lin H, Peddada SD. *Multigroup analysis of compositions of microbiomes with covariate adjustments and repeated measures.* *Nature Methods* 2024; 21:83-91. | `PMID 38158428` · [`DOI 10.1038/s41592-023-02092-7`](https://doi.org/10.1038/s41592-023-02092-7) |
| Cross-method DA disagreement | Nearing JT, Douglas GM, Hayes MG, et al. *Microbiome differential abundance methods produce different results across 38 datasets.* *Nature Communications* 2022; 13:342. | `PMID 35039521` · [`DOI 10.1038/s41467-022-28034-z`](https://doi.org/10.1038/s41467-022-28034-z) |
| Compositional microbiome framework | Gloor GB, Macklaim JM, Pawlowsky-Glahn V, Egozcue JJ. *Microbiome Datasets Are Compositional: And This Is Not Optional.* *Frontiers in Microbiology* 2017; 8:2224. | `PMID 29187837` · [`DOI 10.3389/fmicb.2017.02224`](https://doi.org/10.3389/fmicb.2017.02224) |
| Reagent / kitome contamination | Salter SJ, Cox MJ, Turek EM, et al. *Reagent and laboratory contamination can critically impact sequence-based microbiome analyses.* *BMC Biology* 2014; 12:87. | `PMID 25387460` · [`DOI 10.1186/s12915-014-0087-z`](https://doi.org/10.1186/s12915-014-0087-z) |
| Rarefaction debate (against) | McMurdie PJ, Holmes S. *Waste not, want not: why rarefying microbiome data is inadmissible.* *PLoS Computational Biology* 2014; 10(4):e1003531. | `PMID 24699258` · [`DOI 10.1371/journal.pcbi.1003531`](https://doi.org/10.1371/journal.pcbi.1003531) |
| Rarefaction debate (for) | Schloss PD. *Rarefaction is currently the best approach to control for uneven sequencing effort in amplicon sequence analyses.* *mSphere* 2024; 9(2):e00354-23. | `PMID 38251877` · [`DOI 10.1128/msphere.00354-23`](https://doi.org/10.1128/msphere.00354-23) |
| `PERMANOVA` vs. dispersion | Anderson MJ, Walsh DCI. *PERMANOVA, ANOSIM, and the Mantel test in the face of heterogeneous dispersions: what null hypothesis are you testing?* *Ecological Monographs* 2013; 83(4):557-574. | [`DOI 10.1890/12-2010.1`](https://doi.org/10.1890/12-2010.1) |
| Anna Karenina principle | Zaneveld JR, McMinds R, Vega Thurber R. *Stress and stability: applying the Anna Karenina principle to animal microbiomes.* *Nature Microbiology* 2017; 2:17121. | `PMID 28836573` · [`DOI 10.1038/nmicrobiol.2017.121`](https://doi.org/10.1038/nmicrobiol.2017.121) |

## Primary Code Repositories

- Baxter GLNE007 (MIT): <https://github.com/SchlossLab/Baxter_glne007Modeling_GenomeMed_2015>
- Decontam manuscript analyses: <https://github.com/benjjneb/DecontamManuscript>
- Karstens low-biomass 16S benchmark: <https://github.com/lakarstens/ControllingContaminants16S>
