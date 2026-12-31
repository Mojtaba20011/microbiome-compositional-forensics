"""Reusable pure-Python compositional and preprocessing helpers for microbiome auditing."""

from __future__ import annotations

import io
from pathlib import Path
from typing import Union

import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform


def read_tsv_universal_newlines(path: Union[str, Path], **kwargs) -> pd.DataFrame:
    """Read a TSV file after normalizing CRLF and classic Mac CR-only line endings.

    Baxter et al. (2016) metadata.tsv contains 490 bare CR ('\\r') separators and
    zero LF ('\\n') characters, which can break naive line-oriented parsers.
    """
    raw = Path(path).read_bytes()
    text = raw.decode("utf-8").replace("\r\n", "\n").replace("\r", "\n")
    return pd.read_csv(io.StringIO(text), sep="\t", **kwargs)


def clr_transform(counts: Union[np.ndarray, pd.DataFrame], pseudocount: float = 0.5) -> np.ndarray:
    """Compute row-wise Centered Log-Ratio (CLR) transformation.

    Parameters
    ----------
    counts : 2D array-like (samples x features)
        Non-negative count or abundance matrix.
    pseudocount : float, default 0.5
        Additive constant applied before log. Use 0.0 only on strictly positive matrices.
    """
    arr = np.asarray(counts, dtype=np.float64)
    if arr.ndim != 2:
        raise ValueError(f"Expected 2D matrix (samples x features), got shape {arr.shape}")
    if np.any(arr < 0):
        raise ValueError("Counts matrix contains negative values.")
    shifted = arr + float(pseudocount)
    if np.any(shifted <= 0):
        raise ValueError("Non-positive values remain after pseudocount; increase pseudocount > 0.")
    log_vals = np.log(shifted)
    row_means = np.mean(log_vals, axis=1, keepdims=True)
    return log_vals - row_means


def aitchison_distance_matrix(
    counts: Union[np.ndarray, pd.DataFrame],
    pseudocount: float = 0.5,
) -> np.ndarray:
    """Compute pairwise Aitchison distance (Euclidean distance on CLR-transformed rows)."""
    clr = clr_transform(counts, pseudocount=pseudocount)
    return squareform(pdist(clr, metric="euclidean"))


def rarefy_counts(
    counts: Union[np.ndarray, pd.DataFrame],
    depth: int,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray]:
    """Deterministically rarefy samples without replacement to an exact integer depth.

    Returns
    -------
    rarefied : np.ndarray of int64 (kept_samples x features)
    kept_mask : np.ndarray of bool (n_samples,)
        True for samples with total count >= depth.
    """
    if depth <= 0:
        raise ValueError(f"Rarefaction depth must be positive, got {depth}")
    arr = np.asarray(counts, dtype=np.int64)
    if arr.ndim != 2:
        raise ValueError(f"Expected 2D integer matrix (samples x features), got shape {arr.shape}")
    if np.any(arr < 0):
        raise ValueError("Counts matrix contains negative values.")

    row_sums = arr.sum(axis=1)
    kept_mask = row_sums >= depth
    rng = np.random.default_rng(seed)

    out_rows = []
    n_features = arr.shape[1]
    for row, keep in zip(arr, kept_mask):
        if not keep:
            continue
        expanded = np.repeat(np.arange(n_features, dtype=np.int64), row)
        chosen = rng.choice(expanded, size=depth, replace=False)
        out_rows.append(np.bincount(chosen, minlength=n_features))

    rarefied = np.vstack(out_rows).astype(np.int64) if out_rows else np.empty((0, n_features), dtype=np.int64)
    return rarefied, kept_mask
