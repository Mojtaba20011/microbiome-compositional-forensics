"""End-to-end generic pipeline test and JSON/CSV/HTML parity checks."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
SYNTH_CFG = REPO_ROOT / "examples" / "synthetic_cohort" / "config.yaml"
TAB_DIR = REPO_ROOT / "results" / "tables"
FIG_DIR = REPO_ROOT / "results" / "figures"
REPORT_HTML = REPO_ROOT / "results" / "report.html"


def test_generic_pipeline_e2e_on_synthetic_cohort(tmp_path: Path) -> None:
    out_dir = tmp_path / "generic_out"
    res = subprocess.run(
        [
            sys.executable,
            str(REPO_ROOT / "src" / "run_pipeline.py"),
            "--mode",
            "generic",
            "--config",
            str(SYNTH_CFG),
            "--out-dir",
            str(out_dir),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert res.returncode == 0, f"STDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"

    manifest_path = out_dir / "run_manifest.json"
    da_path = out_dir / "differential_abundance.csv"
    beta_path = out_dir / "beta_ordination.csv"
    report_path = out_dir / "report.html"
    assert manifest_path.exists()
    assert da_path.exists()
    assert beta_path.exists()
    assert report_path.exists()

    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert manifest["validation_summary"]["n_samples_overlap"] == 44
    assert manifest["contamination_summary"]["n_blanks"] == 4
    assert "Taxon_25" in manifest["contamination_summary"]["blank_enriched_taxa"]

    da = pd.read_csv(da_path)
    sig_hc3 = set(da.loc[da["q_hc3"] < 0.05, "taxon_id"])
    assert {"Taxon_01", "Taxon_02", "Taxon_03"}.issubset(sig_hc3)


def test_benchmark_outputs_parity_and_no_na_pairwise() -> None:
    km_path = TAB_DIR / "key_metrics.json"
    disp_path = TAB_DIR / "stage2_betadisper_summary.csv"
    if not km_path.exists() or not disp_path.exists():
        return  # Skip when running on skeleton checkout without results

    disp = pd.read_csv(disp_path)
    for col in ("pw_adenoma_normal_p", "pw_cancer_normal_p", "pw_cancer_adenoma_p"):
        assert col in disp.columns
        assert disp[col].isna().sum() == 0, f"Unexpected NA values in {col}"

    km = json.loads(km_path.read_text(encoding="utf-8"))
    assert km["cohort_a_baxter"]["n_samples"] == 490
    assert km["cohort_a_baxter"]["n_complete_covariates"] == 488
    assert km["stage2_beta_diversity"]["primary_distance"] == "Aitchison_Genus"

    html_text = REPORT_HTML.read_text(encoding="utf-8")
    expected_figs = [
        "fig01_metadata_and_site_confounding.png",
        "fig02_permanova_vs_betadisper.png",
        "fig03_compositional_da_and_nulls.png",
        "fig04_decontam_kitome_benchmark.png",
        "fig05_perturbation_verdict_matrix.png",
    ]
    for fn in expected_figs:
        assert fn in html_text, f"Figure reference missing in report.html: {fn}"
        assert (FIG_DIR / fn).exists(), f"Figure file missing on disk: {fn}"
