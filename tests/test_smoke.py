"""Unit and negative validation smoke tests (<5s, no real data required)."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from microbiome_utils import (  # noqa: E402
    aitchison_distance_matrix,
    clr_transform,
    rarefy_counts,
    read_tsv_universal_newlines,
)
from validate_inputs import validate_generic_inputs  # noqa: E402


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
    for i in range(3):
        for j in range(3):
            for k in range(3):
                assert dist[i, k] <= dist[i, j] + dist[j, k] + 1e-12


def test_rarefy_counts_exact_depth_and_determinism() -> None:
    counts = np.array(
        [
            [10, 20, 30],
            [2, 3, 1],
            [0, 40, 40],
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


def _write_cfg(tmp_path: Path, counts_df: pd.DataFrame, meta_df: pd.DataFrame, contam: bool = False) -> Path:
    counts_df.to_csv(tmp_path / "counts.tsv", sep="\t", index=False)
    meta_df.to_csv(tmp_path / "meta.tsv", sep="\t", index=False)
    cfg_path = tmp_path / "config.yaml"
    cfg_path.write_text(
        f"""seed: 42
input:
  counts: counts.tsv
  metadata: meta.tsv
metadata:
  sample_id: sample_id
  condition: condition
  reference_level: control
  case_level: case
  covariates: [age]
controls:
  negative_control: is_blank
  dna_concentration: dna_conc
analysis:
  beta_diversity: true
  differential_abundance: true
  contamination_audit: {str(contam).lower()}
""",
        encoding="utf-8",
    )
    return cfg_path


def test_validate_rejects_mismatched_sample_ids(tmp_path: Path) -> None:
    counts = pd.DataFrame({"sample_id": ["S1", "S2"], "T1": [10, 20], "T2": [5, 15]})
    meta = pd.DataFrame({"sample_id": ["S1", "S3"], "condition": ["control", "case"], "age": [50, 60]})
    res = validate_generic_inputs(_write_cfg(tmp_path, counts, meta))
    assert not res.ok
    assert any("missing from metadata" in e for e in res.errors)


def test_validate_rejects_negative_and_non_integer_counts(tmp_path: Path) -> None:
    counts = pd.DataFrame({"sample_id": ["S1", "S2"], "T1": [-1, 20], "T2": [5.5, 15]})
    meta = pd.DataFrame({"sample_id": ["S1", "S2"], "condition": ["control", "case"], "age": [50, 60]})
    res = validate_generic_inputs(_write_cfg(tmp_path, counts, meta))
    assert not res.ok
    assert any("negative" in e.lower() for e in res.errors)
    assert any("non-integer" in e.lower() for e in res.errors)


def test_validate_rejects_missing_covariate(tmp_path: Path) -> None:
    counts = pd.DataFrame({"sample_id": ["S1", "S2"], "T1": [10, 20], "T2": [5, 15]})
    meta = pd.DataFrame({"sample_id": ["S1", "S2"], "condition": ["control", "case"]})
    res = validate_generic_inputs(_write_cfg(tmp_path, counts, meta))
    assert not res.ok
    assert any("age" in e for e in res.errors)


def test_validate_warns_when_blanks_missing_for_contamination_audit(tmp_path: Path) -> None:
    counts = pd.DataFrame({"sample_id": ["S1", "S2"], "T1": [10, 20], "T2": [5, 15]})
    meta = pd.DataFrame({"sample_id": ["S1", "S2"], "condition": ["control", "case"], "age": [50, 60]})
    res = validate_generic_inputs(_write_cfg(tmp_path, counts, meta, contam=True))
    assert res.ok
    assert any("negative_control" in w or "blank" in w.lower() for w in res.warnings)
