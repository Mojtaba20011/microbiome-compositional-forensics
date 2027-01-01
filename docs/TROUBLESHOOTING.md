# Troubleshooting Guide

## 1. Windows PowerShell + WSL2 R Execution
- **Issue:** `wsl -d Ubuntu-24.04 -- bash -lc "... (parens) ..."` fails with bash syntax error when PowerShell 5.1 strips nested double quotes.
- **Fix:** Invoke the environment's `Rscript` directly:
  ```powershell
  wsl -d Ubuntu-24.04 -- /home/<user>/micromamba/envs/microbiome-r/bin/Rscript src/02_beta_diversity_and_dispersion.R --repo-root .
  ```
- **Custom WSL2 distro or env name:** Set `$env:WSL_DISTRO` and `$env:R_CONDA_ENV` (or `$env:WSL_RSCRIPT_BIN`) before calling `src/run_pipeline.py --mode benchmark`.

## 2. `PyYAML` Missing on Local Python
- **Symptom:** `RuntimeError: PyYAML is required to read YAML config files.`
- **Fix:** Install pinned dependencies: `uv pip install --python .venv\Scripts\python.exe -r requirements.txt`.

## 3. `ANCOM-BC2` / `MaAsLin2` Conda Conflict
- **Note:** `MaAsLin2` is intentionally omitted from `environment.yml` because its bioconda recipe conflicts with `biobase` under `r-base=4.4` + `ANCOMBC 2.8.0`. Use the provided `LinDA_Adjusted`, `ANCOMBC2_Adjusted`, `ALDEx2_GLM_Adjusted`, and `CLR_OLS_Adjusted_HC3` comparisons instead.

## 4. Using Docker (Zero Windows/WSL2 Dependency)
```bash
docker build -t microbiome-forensics:2.0 .
docker run --rm -v "$(pwd)/results:/app/results" microbiome-forensics:2.0 \
  --mode generic --config examples/synthetic_cohort/config.yaml --out-dir results/demo_generic_audit
```

## 5. `reconcile_numbers.py --verify-lock` Fails After Editing a File
- **Cause:** Any edit to tracked files in `src/`, `results/`, `docs/`, `tests/`, `requirements.txt`, or `README.md` invalidates the SHA-256 lock.
- **Fix:** Re-run `python src/reconcile_numbers.py` **last** (after all edits and figure inspections) and verify with `python src/reconcile_numbers.py --verify-lock`.

## 6. Classic Mac `\r`-Only Line Endings
- Baxter GLNE007 `metadata.tsv` uses bare `\r` separators. Always parse TSV inputs using `read_tsv_universal_newlines()` from `src/microbiome_utils.py`.
