# Input Format Specification

To run the generic pipeline without editing source code:

```bash
python src/run_pipeline.py --mode generic --config path/to/config.yaml --out-dir results/my_audit
```

## Required Files

### 1. Feature Table (`input.counts`, TSV)
- Rows = samples, columns = features (OTUs, ASVs, or collapsed genera).
- First column must match `metadata.sample_id` (default: `sample_id`).
- Values must be **finite, non-negative raw integers** (no pre-normalized TSS proportions, no `NaN`, no negative values).
- Zero-read samples are rejected by `src/validate_inputs.py`.

### 2. Sample Metadata (`input.metadata`, TSV)
- Must contain exact 1-to-1 sample ID parity with `input.counts` (no duplicates, no missing IDs).
- Must contain the target column named in `metadata.condition` with at least 2 non-missing levels.
- Optional columns referenced by `config.yaml`:
  - `metadata.site`: clinical center / cohort site (used for confounding checks and stratified null permutation).
  - `metadata.batch`: plate / sequencing run / batch ID.
  - `metadata.covariates`: list of numeric or categorical adjustment variables.
  - `controls.negative_control`: boolean or `0`/`1` flag indicating negative extraction blanks (`true`, `1`, `yes`, `blank`, `control`).
  - `controls.dna_concentration`: positive numeric DNA concentration (e.g., `ng/uL`).

### 3. Taxonomy Table (`input.taxonomy`, optional TSV)
- Must contain a `taxon_id` column matching feature column names in `input.counts`.
- Additional rank columns (`Kingdom`, `Phylum`, `Class`, `Order`, `Family`, `Genus`) are preserved for reporting.

## Line Endings & Encoding
- UTF-8 encoding is expected. Both LF (`\n`), CRLF (`\r\n`), and classic Mac CR-only (`\r`) line endings are normalized automatically via `read_tsv_universal_newlines()`.
- Reference example: see [`examples/synthetic_cohort/`](../examples/synthetic_cohort/) for a complete working set of `feature_table.tsv`, `metadata.tsv`, `taxonomy.tsv`, and `config.yaml`.
