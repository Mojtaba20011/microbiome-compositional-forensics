"""Lightweight smoke tests on synthetic toy matrices (<2s, no real data required)."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from microbiome_utils import (  # noqa: E402
    aitchison_distance_matrix,
    clr_transform,
    rarefy_counts,
    read_tsv_universal_newlines,
)


def test_clr_zero_sum_and_scale_invariance() -> None:
    counts = np.array(
        [
            [10, 20, 30, 40],
            [5, 15, 25, 55],
            [1, 2, 3, 4],
        ],
        dtype=np.float64,
    )
    clr = clr_transform(counts, pseudocount=0.0)
    assert np.allclose(clr.sum(axis=1), 0.0, atol=1e-10)

    scaled = counts * 7.5
    clr_scaled = clr_transform(scaled, pseudocount=0.0)
    assert np.allclose(clr, clr_scaled, atol=1e-10)


def test_aitchison_distance_metric_properties() -> None:
    counts = np.array(
        [
            [100, 10, 5, 0],
            [80, 20, 10, 5],
            [0, 5, 40, 60],
        ],
        dtype=np.float64,
    )
    dist = aitchison_distance_matrix(counts, pseudocount=0.5)
    assert dist.shape == (3, 3)
    assert np.allclose(dist, dist.T, atol=1e-12)
    assert np.allclose(np.diag(dist), 0.0, atol=1e-12)
    assert np.all(dist >= 0.0)
    # Triangle inequality
    for i in range(3):
        for j in range(3):
            for k in range(3):
                assert dist[i, k] <= dist[i, j] + dist[j, k] + 1e-12


def test_rarefy_counts_exact_depth_and_determinism() -> None:
    counts = np.array(
        [
            [10, 20, 30],  # sum 60 (keep)
            [2, 3, 1],     # sum 6  (drop)
            [0, 40, 40],   # sum 80 (keep)
        ],
        dtype=np.int64,
    )
    r1, mask1 = rarefy_counts(counts, depth=25, seed=123)
    r2, mask2 = rarefy_counts(counts, depth=25, seed=123)

    assert np.array_equal(mask1, np.array([True, False, True]))
    assert np.array_equal(mask1, mask2)
    assert r1.shape == (2, 3)
    assert np.issubdtype(r1.dtype, np.integer)
    assert np.all(r1.sum(axis=1) == 25)
    assert np.array_equal(r1, r2)


def test_read_tsv_universal_newlines_handles_cr_only(tmp_path: Path) -> None:
    cr_tsv = tmp_path / "baxter_like.tsv"
    cr_tsv.write_bytes(b"sample\tdx\tSite\rs1\tnormal\tToronto\rs2\tcancer\tDana Farber\r")
    df = read_tsv_universal_newlines(cr_tsv)
    assert list(df.columns) == ["sample", "dx", "Site"]
    assert len(df) == 2
    assert df.loc[0, "dx"] == "normal"
    assert df.loc[1, "Site"] == "Dana Farber"
