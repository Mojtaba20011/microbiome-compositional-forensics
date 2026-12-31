# Data Provenance, Licensing & Resource Budget

## Status

**Stage 0 Verified & SHA-256 Locked:** All 11 source files (`12,418,494` bytes / `11.84 MiB`) have been downloaded into `data/raw/`, verified for exact byte length, and locked in `data/raw/manifest_sha256.json` (`--verify-only` passed `11/11`).

## Selected Cohorts (3 Open-Access Benchmarks, `12,418,494` Bytes / `11.84 MiB`)

### Cohort A: Baxter et al. (2016) — GLNE007 Colorectal Cancer 16S rRNA

| Field | Value |
|---|---|
| **Official Publication** | Baxter NT, Ruffin MT 4th, Rogers MAM, Schloss PD. *Microbiota-based model improves the sensitivity of fecal immunochemical test for detecting colonic lesions.* *Genome Medicine* 2016; 8:37 (`PMID 27056827`, `DOI 10.1186/s13073-016-0290-3`) |
| **Primary Author Repository** | `https://github.com/SchlossLab/Baxter_glne007Modeling_GenomeMed_2015` (**MIT License**) |
| **Raw Sequencing Reads** | NCBI SRA `SRP062005` |
| **Access / License** | Fully open public access (`CC-BY 4.0` paper; MIT repo). Zero controlled-access gates. |
| **Verified Cohort Summary** | `n = 490` unique patients, `27` metadata columns (`dx`: `adenoma = 198`, `normal = 172`, `cancer = 120`; `Dx_Bin`: `Normal = 122`, `High Risk Normal = 50`, `Adenoma = 89`, `adv Adenoma = 109`, `Cancer = 120`; `Abx`: `0 = 485`, `1 = 5`) |

**Pre-Identified Input & Confounding Findings (Stage 0 Preview):**
- **Multi-center recruitment confounding (`Site x dx`):**
  - `Dana Farber` (`n = 120`): `32` adenoma, `51` cancer (`42.5%`), `37` normal
  - `MD Anderson` (`n = 95`): `9` adenoma (`9.5%`), `24` cancer, `62` normal (`65.3%`)
  - `Toronto` (`n = 168`): `124` adenoma (`73.8%`), `19` cancer (`11.3%`), `25` normal
  - `U Michigan` (`n = 107`): `33` adenoma, `26` cancer, `48` normal
- **Line-ending anomaly:** `data/metadata.tsv` uses classic Mac CR-only line endings (`490` `\r`, `0` `\n`), which breaks naive parsers unless normalized via `read_tsv_universal_newlines()` in `src/microbiome_utils.py`.

### Cohort B: Davis et al. (2018) / Proctor et al. (2018) — Human Oral Mucosa 16S

| Field | Value |
|---|---|
| **Official Publications** | Davis NM et al. *Simple statistical identification and removal of contaminant sequences in marker-gene and metagenomics data.* *Microbiome* 2018; 6:226 (`PMID 30558773`, `PMCID PMC6298009`, `DOI 10.1186/s40168-018-0605-2`); Proctor DM et al. *A spatial gradient of bacterial diversity in the human oral cavity shaped by salivary flow.* *Nature Communications* 2018; 9:681 (`PMID 29445129`, `PMCID PMC5814429`, `DOI 10.1038/s41467-018-02900-1`) |
| **Repository** | `https://github.com/benjjneb/DecontamManuscript` |
| **Access / License** | Fully open public access (`CC-BY 4.0` articles). Retain attribution to original authors. |
| **Why Selected** | Clinical DADA2 ASV `phyloseq` object with DNA concentrations (`decontam` frequency), multiple negative blanks (`decontam` prevalence + combined), extraction protocol/plate batches (`plate` vs. `tube`), known forensics traps (`P1104C08703R00` double-pooled outlier; `R04` PCR barcode replicates), and orthogonal Salter (2014) contaminant + HOMD oral resident ground-truth databases. |

### Cohort C: Karstens et al. (2019) — ZymoBIOMICS Mock Dilution Titration

| Field | Value |
|---|---|
| **Official Publication** | Karstens L, Asquith M, Davin S, Fair D, Gregory WT, Wolfe AJ, Braun J, McWeeney S. *Controlling for Contaminants in Low-Biomass 16S rRNA Gene Sequencing Experiments.* *mSystems* 2019; 4(4):e00290-19 (`PMID 31164453`, `DOI 10.1128/mSystems.00290-19`) |
| **Repository** | `https://github.com/lakarstens/ControllingContaminants16S` |
| **Raw Sequencing Reads** | NCBI SRA `SRP155048` |
| **Access / License** | Fully open public access (`CC-BY 4.0` article). |
| **Why Selected** | 9-step 3-fold serial dilution (`D0` neat `138.8 ng/uL` down to `D8` `1:6,561` `13.8 ng/uL` plus extraction blank `10.5 ng/uL`) of a known 8-species ZymoBIOMICS mock community for exact ground-truth sensitivity/specificity titration of low-biomass kitome takeover and `decontam` frequency mode. |

## Verified File Manifest (11 Files, `12,418,494` Bytes / `11.84 MiB`)

| ID | Cohort | Local Relative Path | Bytes | Source URL | SHA-256 |
|---|---|---|---:|---|---|
| `baxter_shared_raw` | A | `data/raw/baxter_glne007/glne007.final.an.unique_list.shared` | `9,464,782` | [raw](https://raw.githubusercontent.com/SchlossLab/Baxter_glne007Modeling_GenomeMed_2015/master/data/glne007.final.an.unique_list.shared) | `8af201dfc267...` |
| `baxter_shared_sub` | A | `data/raw/baxter_glne007/glne007.final.an.unique_list.0.03.subsample.0.03.filter.shared` | `384,810` | [raw](https://raw.githubusercontent.com/SchlossLab/Baxter_glne007Modeling_GenomeMed_2015/master/data/glne007.final.an.unique_list.0.03.subsample.0.03.filter.shared) | `ed82cf3b3699...` |
| `baxter_taxonomy` | A | `data/raw/baxter_glne007/glne007.final.an.unique_list.0.03.cons.taxonomy` | `1,122,235` | [raw](https://raw.githubusercontent.com/SchlossLab/Baxter_glne007Modeling_GenomeMed_2015/master/data/glne007.final.an.unique_list.0.03.cons.taxonomy) | `668f8fde192a...` |
| `baxter_metadata` | A | `data/raw/baxter_glne007/metadata.tsv` | `46,855` | [raw](https://raw.githubusercontent.com/SchlossLab/Baxter_glne007Modeling_GenomeMed_2015/master/data/metadata.tsv) | `cfb8e5711625...` |
| `baxter_sra_map` | A | `data/raw/baxter_glne007/glne007.files` | `25,013` | [raw](https://raw.githubusercontent.com/SchlossLab/Baxter_glne007Modeling_GenomeMed_2015/master/data/glne007.files) | `8bc09c059d21...` |
| `davis_oral_ps` | B | `data/raw/davis_oral_decontam/hypo_sa1_0001_DADA2_ps_new.Rdata` | `269,320` | [raw](https://raw.githubusercontent.com/benjjneb/DecontamManuscript/master/Analyses/OralContamination/hypo_sa1_0001_DADA2_ps_new.Rdata) | `b384ea17bbdd...` |
| `davis_oral_tax` | B | `data/raw/davis_oral_decontam/TAXannotate.csv` | `947,813` | [raw](https://raw.githubusercontent.com/benjjneb/DecontamManuscript/master/Analyses/OralContamination/TAXannotate.csv) | `7509018cfa37...` |
| `davis_salter_db` | B | `data/raw/davis_oral_decontam/contamination_database.csv` | `63,385` | [raw](https://raw.githubusercontent.com/benjjneb/DecontamManuscript/master/Analyses/OralContamination/contamination_database.csv) | `571516da1e8c...` |
| `davis_homd_db` | B | `data/raw/davis_oral_decontam/oral_database.csv` | `3,363` | [raw](https://raw.githubusercontent.com/benjjneb/DecontamManuscript/master/Analyses/OralContamination/oral_database.csv) | `0ae7bef98bf3...` |
| `karstens_mock_rd` | C | `data/raw/karstens_mock_dilution/mockDilutions.RData` | `90,365` | [raw](https://raw.githubusercontent.com/lakarstens/ControllingContaminants16S/master/Analyses/mockDilutions.RData) | `338925dd0575...` |
| `karstens_map_csv` | C | `data/raw/karstens_mock_dilution/map.csv` | `553` | [raw](https://raw.githubusercontent.com/lakarstens/ControllingContaminants16S/master/map.csv) | `b7e1fe8755e9...` |

## Resource Budget & Git Hygiene

- **Host RAM Budget:** 16 GB system RAM; target peak RSS `<= 10.0 GiB` (all three cohorts combined are `11.84 MiB` on disk and require no GPU).
- **Git Hygiene:** All files under `data/raw/` (except `.gitkeep` and `manifest_sha256.json`) and `data/processed/` are excluded via `.gitignore` and reproduced deterministically via `src/00_fetch_data.py`.
- **Dual Runtime:** Windows Python 3.12 (`.venv`, pinned in `requirements.txt`) for ingestion, metadata forensics, figures, report build, and smoke tests; WSL2 Ubuntu-24.04 `micromamba` (`microbiome-r`, pinned in `environment.yml`, verified in `results/audits/r_session_info.txt`) for `ANCOMBC`, `ALDEx2`, `vegan`, `decontam`, and `phyloseq`.
