"""Generic input and metadata validation for microbiome-compositional-forensics.

Validates feature table, metadata TSV, optional taxonomy TSV, and config.yaml
before running downstream compositional auditing. Produces clear, actionable
error messages for missing files, missing columns, misaligned sample IDs,
negative or non-integer counts, NaN values, or missing contamination controls.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np
import pandas as pd

try:
    import yaml  # type: ignore
except ImportError:  # pragma: no cover
    yaml = None

from microbiome_utils import read_tsv_universal_newlines


@dataclass
class ValidationResult:
    ok: bool
    errors: List[str] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)
    summary: Dict[str, Any] = field(default_factory=dict)


def load_config(config_path: Path) -> Dict[str, Any]:
    """Load a YAML (or JSON) configuration file."""
    path = Path(config_path)
    if not path.exists():
        raise FileNotFoundError(f"Config file not found: {path}")
    text = path.read_text(encoding="utf-8")
    if path.suffix.lower() == ".json":
        return json.loads(text)
    if yaml is None:
        raise RuntimeError(
            "PyYAML is required to read YAML config files. Install with: pip install PyYAML"
        )
    data = yaml.safe_load(text)
    if not isinstance(data, dict):
        raise ValueError(f"Config file {path} must parse to a YAML mapping/dict.")
    return data


def _resolve_path(base_dir: Path, rel_or_abs: Optional[str]) -> Optional[Path]:
    if not rel_or_abs:
        return None
    p = Path(rel_or_abs)
    return p if p.is_absolute() else (base_dir / p)


def validate_generic_inputs(config_path: Path) -> ValidationResult:
    """Validate counts, metadata, optional taxonomy, and control settings from config.yaml."""
    cfg = load_config(config_path)
    base_dir = Path(config_path).resolve().parent
    errors: List[str] = []
    warnings: List[str] = []

    inp = cfg.get("input", {})
    meta_cfg = cfg.get("metadata", {})
    ctrl_cfg = cfg.get("controls", {})
    analysis_cfg = cfg.get("analysis", {})
    params_cfg = cfg.get("parameters", {})

    counts_path = _resolve_path(base_dir, inp.get("counts"))
    meta_path = _resolve_path(base_dir, inp.get("metadata"))
    tax_path = _resolve_path(base_dir, inp.get("taxonomy"))

    sample_id_col = str(meta_cfg.get("sample_id", "sample_id"))
    condition_col = meta_cfg.get("condition")
    site_col = meta_cfg.get("site")
    batch_col = meta_cfg.get("batch")
    covariates = list(meta_cfg.get("covariates") or [])
    neg_col = ctrl_cfg.get("negative_control")
    dna_col = ctrl_cfg.get("dna_concentration")

    if counts_path is None or not counts_path.exists():
        errors.append(f"Missing feature table (input.counts): {counts_path}")
    if meta_path is None or not meta_path.exists():
        errors.append(f"Missing metadata table (input.metadata): {meta_path}")
    if tax_path is not None and not tax_path.exists():
        errors.append(f"Missing taxonomy table (input.taxonomy): {tax_path}")

    if errors:
        return ValidationResult(ok=False, errors=errors, warnings=warnings)

    counts_df = read_tsv_universal_newlines(counts_path)
    meta_df = read_tsv_universal_newlines(meta_path)
    tax_df = read_tsv_universal_newlines(tax_path) if tax_path is not None else None

    if sample_id_col not in counts_df.columns:
        errors.append(f"Feature table missing sample ID column '{sample_id_col}'. Found: {list(counts_df.columns[:8])}")
    if sample_id_col not in meta_df.columns:
        errors.append(f"Metadata table missing sample ID column '{sample_id_col}'. Found: {list(meta_df.columns[:8])}")
    if errors:
        return ValidationResult(ok=False, errors=errors, warnings=warnings)

    counts_df[sample_id_col] = counts_df[sample_id_col].astype(str).str.strip()
    meta_df[sample_id_col] = meta_df[sample_id_col].astype(str).str.strip()

    if counts_df[sample_id_col].duplicated().any():
        dups = counts_df.loc[counts_df[sample_id_col].duplicated(), sample_id_col].tolist()[:5]
        errors.append(f"Duplicate sample IDs in feature table: {dups}")
    if meta_df[sample_id_col].duplicated().any():
        dups = meta_df.loc[meta_df[sample_id_col].duplicated(), sample_id_col].tolist()[:5]
        errors.append(f"Duplicate sample IDs in metadata table: {dups}")

    s_counts = set(counts_df[sample_id_col])
    s_meta = set(meta_df[sample_id_col])
    only_counts = sorted(s_counts - s_meta)
    only_meta = sorted(s_meta - s_counts)
    overlap = sorted(s_counts & s_meta)
    if not overlap:
        errors.append("Zero overlapping sample IDs between feature table and metadata.")
    if only_counts:
        errors.append(f"Sample IDs in feature table missing from metadata ({len(only_counts)}): {only_counts[:5]}")
    if only_meta:
        errors.append(f"Sample IDs in metadata missing from feature table ({len(only_meta)}): {only_meta[:5]}")

    # Feature matrix numeric/non-negative/integer checks
    feat_cols = [c for c in counts_df.columns if c != sample_id_col]
    if not feat_cols:
        errors.append("Feature table contains zero feature columns.")
    else:
        raw_mat = counts_df[feat_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64)
        if np.isnan(raw_mat).any():
            n_na = int(np.isnan(raw_mat).sum())
            errors.append(f"Feature table contains {n_na} NaN or non-numeric entries.")
        else:
            if np.any(raw_mat < 0):
                errors.append("Feature table contains negative count values.")
            if not np.all(raw_mat == np.floor(raw_mat)):
                errors.append("Feature table contains non-integer values; raw integer counts are required.")
            if np.any(raw_mat.sum(axis=1) <= 0):
                zero_ids = counts_df.loc[raw_mat.sum(axis=1) <= 0, sample_id_col].tolist()[:5]
                errors.append(f"Feature table contains zero-read samples: {zero_ids}")

    # Metadata column checks
    if analysis_cfg.get("differential_abundance", True) or analysis_cfg.get("beta_diversity", True):
        if not condition_col or condition_col not in meta_df.columns:
            errors.append(f"Required condition column '{condition_col}' missing from metadata.")
        else:
            uniq_cond = meta_df[condition_col].dropna().unique().tolist()
            if len(uniq_cond) < 2:
                errors.append(f"Condition column '{condition_col}' must have >= 2 non-missing levels, found: {uniq_cond}")

    if site_col and site_col not in meta_df.columns:
        warnings.append(f"Configured site column '{site_col}' not found in metadata; proceeding without site stratification.")
    if batch_col and batch_col not in meta_df.columns:
        warnings.append(f"Configured batch column '{batch_col}' not found in metadata.")
    for cov in covariates:
        if cov not in meta_df.columns:
            errors.append(f"Configured covariate column '{cov}' missing from metadata.")

    # Contamination controls check
    n_blanks = 0
    has_dna = False
    if analysis_cfg.get("contamination_audit", False):
        if neg_col and neg_col in meta_df.columns:
            neg_vals = meta_df[neg_col].astype(str).str.lower().isin(["true", "1", "yes", "blank", "control"])
            n_blanks = int(neg_vals.sum())
            if n_blanks == 0:
                warnings.append(
                    f"contamination_audit is enabled, but column '{neg_col}' has 0 negative controls; prevalence mode unavailable."
                )
            elif n_blanks == 1:
                warnings.append(
                    f"Only n=1 negative control found in '{neg_col}'; prevalence-based decontamination has limited power."
                )
        else:
            warnings.append(
                f"contamination_audit is enabled, but negative_control column '{neg_col}' is absent from metadata."
            )
        if dna_col and dna_col in meta_df.columns:
            dna_vals = pd.to_numeric(meta_df[dna_col], errors="coerce")
            has_dna = bool((dna_vals.notna() & (dna_vals > 0)).sum() >= 3)
            if not has_dna:
                warnings.append(f"Column '{dna_col}' has fewer than 3 positive numeric values; frequency check skipped.")
        else:
            warnings.append(f"DNA concentration column '{dna_col}' not found; frequency check skipped.")

    # Taxonomy alignment check
    if tax_df is not None:
        if "taxon_id" not in tax_df.columns:
            errors.append(f"Taxonomy table must include a 'taxon_id' column. Found: {list(tax_df.columns)}")
        else:
            tax_ids = set(tax_df["taxon_id"].astype(str).str.strip())
            missing_tax = sorted(set(feat_cols) - tax_ids)
            if missing_tax:
                warnings.append(f"{len(missing_tax)} features in counts table lack entries in taxonomy table.")

    prev_cut = float(params_cfg.get("prevalence_cutoff", 0.10))
    if not (0.0 <= prev_cut < 1.0):
        errors.append(f"parameters.prevalence_cutoff must be in [0, 1), got {prev_cut}.")

    summary = {
        "n_samples_counts": int(len(counts_df)),
        "n_samples_metadata": int(len(meta_df)),
        "n_samples_overlap": int(len(overlap)),
        "n_features": int(len(feat_cols)),
        "has_taxonomy": tax_df is not None,
        "n_blanks": n_blanks,
        "has_dna_concentration": has_dna,
        "condition_column": condition_col,
        "site_column": site_col if (site_col and site_col in meta_df.columns) else None,
        "covariates": covariates,
    }
    return ValidationResult(ok=(len(errors) == 0), errors=errors, warnings=warnings, summary=summary)
