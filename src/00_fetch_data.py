"""Stage 0 deterministic dataset fetcher and SHA-256 manifest builder.

Downloads the 11 verified open-access files (12,418,494 bytes / 11.84 MiB total)
for the three microbiome cohorts used in microbiome-compositional-forensics:
  1. Cohort A: Baxter et al. (2016) GLNE007 CRC 16S rRNA (PMID 27056827)
  2. Cohort B: Davis et al. (2018) / Proctor et al. (2018) Oral 16S (PMID 30558773, 29445129)
  3. Cohort C: Karstens et al. (2019) ZymoBIOMICS Mock Dilution (PMID 31164453)

Usage (when ready to execute Stage 0):
    python src/00_fetch_data.py
    python src/00_fetch_data.py --verify-only
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Dict, List

REPO_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = REPO_ROOT / "data" / "raw"
MANIFEST_PATH = RAW_DIR / "manifest_sha256.json"

DATASETS: List[Dict[str, object]] = [
    # Cohort A: Baxter et al. (2016) GLNE007 CRC 16S rRNA
    {
        "id": "baxter_shared_raw",
        "cohort": "baxter_glne007",
        "rel_path": "baxter_glne007/glne007.final.an.unique_list.shared",
        "url": "https://raw.githubusercontent.com/SchlossLab/Baxter_glne007Modeling_GenomeMed_2015/master/data/glne007.final.an.unique_list.shared",
        "expected_bytes": 9464782,
    },
    {
        "id": "baxter_shared_sub",
        "cohort": "baxter_glne007",
        "rel_path": "baxter_glne007/glne007.final.an.unique_list.0.03.subsample.0.03.filter.shared",
        "url": "https://raw.githubusercontent.com/SchlossLab/Baxter_glne007Modeling_GenomeMed_2015/master/data/glne007.final.an.unique_list.0.03.subsample.0.03.filter.shared",
        "expected_bytes": 384810,
    },
    {
        "id": "baxter_taxonomy",
        "cohort": "baxter_glne007",
        "rel_path": "baxter_glne007/glne007.final.an.unique_list.0.03.cons.taxonomy",
        "url": "https://raw.githubusercontent.com/SchlossLab/Baxter_glne007Modeling_GenomeMed_2015/master/data/glne007.final.an.unique_list.0.03.cons.taxonomy",
        "expected_bytes": 1122235,
    },
    {
        "id": "baxter_metadata",
        "cohort": "baxter_glne007",
        "rel_path": "baxter_glne007/metadata.tsv",
        "url": "https://raw.githubusercontent.com/SchlossLab/Baxter_glne007Modeling_GenomeMed_2015/master/data/metadata.tsv",
        "expected_bytes": 46855,
    },
    {
        "id": "baxter_sra_map",
        "cohort": "baxter_glne007",
        "rel_path": "baxter_glne007/glne007.files",
        "url": "https://raw.githubusercontent.com/SchlossLab/Baxter_glne007Modeling_GenomeMed_2015/master/data/glne007.files",
        "expected_bytes": 25013,
    },
    # Cohort B: Davis et al. (2018) / Proctor et al. (2018) Human Oral Mucosa 16S
    {
        "id": "davis_oral_ps",
        "cohort": "davis_oral_decontam",
        "rel_path": "davis_oral_decontam/hypo_sa1_0001_DADA2_ps_new.Rdata",
        "url": "https://raw.githubusercontent.com/benjjneb/DecontamManuscript/master/Analyses/OralContamination/hypo_sa1_0001_DADA2_ps_new.Rdata",
        "expected_bytes": 269320,
    },
    {
        "id": "davis_oral_tax",
        "cohort": "davis_oral_decontam",
        "rel_path": "davis_oral_decontam/TAXannotate.csv",
        "url": "https://raw.githubusercontent.com/benjjneb/DecontamManuscript/master/Analyses/OralContamination/TAXannotate.csv",
        "expected_bytes": 947813,
    },
    {
        "id": "davis_salter_db",
        "cohort": "davis_oral_decontam",
        "rel_path": "davis_oral_decontam/contamination_database.csv",
        "url": "https://raw.githubusercontent.com/benjjneb/DecontamManuscript/master/Analyses/OralContamination/contamination_database.csv",
        "expected_bytes": 63385,
    },
    {
        "id": "davis_homd_db",
        "cohort": "davis_oral_decontam",
        "rel_path": "davis_oral_decontam/oral_database.csv",
        "url": "https://raw.githubusercontent.com/benjjneb/DecontamManuscript/master/Analyses/OralContamination/oral_database.csv",
        "expected_bytes": 3363,
    },
    # Cohort C: Karstens et al. (2019) ZymoBIOMICS Mock Dilution Series
    {
        "id": "karstens_mock_rd",
        "cohort": "karstens_mock_dilution",
        "rel_path": "karstens_mock_dilution/mockDilutions.RData",
        "url": "https://raw.githubusercontent.com/lakarstens/ControllingContaminants16S/master/Analyses/mockDilutions.RData",
        "expected_bytes": 90365,
    },
    {
        "id": "karstens_map_csv",
        "cohort": "karstens_mock_dilution",
        "rel_path": "karstens_mock_dilution/map.csv",
        "url": "https://raw.githubusercontent.com/lakarstens/ControllingContaminants16S/master/map.csv",
        "expected_bytes": 553,
    },
]


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def download_file(url: str, dest: Path, expected_bytes: int, retries: int = 3, timeout: int = 60) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    last_err: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "microbiome-compositional-forensics/0.1"})
            with urllib.request.urlopen(req, timeout=timeout) as resp, tmp.open("wb") as out:
                while True:
                    chunk = resp.read(256 * 1024)
                    if not chunk:
                        break
                    out.write(chunk)
            actual = tmp.stat().st_size
            if actual != expected_bytes:
                tmp.unlink(missing_ok=True)
                raise RuntimeError(f"Byte-length mismatch for {dest.name}: got {actual}, expected {expected_bytes}")
            tmp.replace(dest)
            return
        except (urllib.error.URLError, TimeoutError, RuntimeError, OSError) as exc:
            last_err = exc
            tmp.unlink(missing_ok=True)
            if attempt < retries:
                time.sleep(2.0 * attempt)
    raise RuntimeError(f"Failed downloading {url} after {retries} attempts: {last_err}")


def verify_manifest() -> int:
    if not MANIFEST_PATH.exists():
        print(f"[ERROR] Manifest not found: {MANIFEST_PATH}", file=sys.stderr)
        return 1
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    failures = 0
    for entry in manifest.get("files", []):
        path = RAW_DIR / entry["rel_path"]
        if not path.exists():
            print(f"[MISSING] {entry['rel_path']}")
            failures += 1
            continue
        actual_bytes = path.stat().st_size
        actual_sha = sha256_file(path)
        if actual_bytes != entry["bytes"] or actual_sha != entry["sha256"]:
            print(
                f"[MISMATCH] {entry['rel_path']}: bytes {actual_bytes}/{entry['bytes']}, "
                f"sha256 {actual_sha[:12]}.../{entry['sha256'][:12]}..."
            )
            failures += 1
        else:
            print(f"[OK] {entry['rel_path']} ({actual_bytes:,} B, {actual_sha[:12]}...)")
    if failures:
        print(f"[FAIL] {failures} file(s) failed verification.", file=sys.stderr)
        return 1
    print(f"[PASS] All {len(manifest.get('files', []))} files verified.")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Fetch and SHA-256 lock raw microbiome datasets.")
    parser.add_argument("--verify-only", action="store_true", help="Verify existing raw files against manifest.")
    args = parser.parse_args()

    if args.verify_only:
        return verify_manifest()

    RAW_DIR.mkdir(parents=True, exist_ok=True)
    records: List[Dict[str, object]] = []
    total_bytes = 0

    for item in DATASETS:
        rel_path = str(item["rel_path"])
        dest = RAW_DIR / rel_path
        expected = int(item["expected_bytes"])
        if dest.exists() and dest.stat().st_size == expected:
            print(f"[SKIP] Already present with exact size: {rel_path}")
        else:
            print(f"[FETCH] {rel_path} ({expected:,} B)...")
            download_file(str(item["url"]), dest, expected)
        actual_bytes = dest.stat().st_size
        digest = sha256_file(dest)
        total_bytes += actual_bytes
        records.append(
            {
                "id": item["id"],
                "cohort": item["cohort"],
                "rel_path": rel_path,
                "url": item["url"],
                "bytes": actual_bytes,
                "sha256": digest,
            }
        )
        print(f"  -> OK {actual_bytes:,} B | SHA-256: {digest[:16]}...")

    manifest = {
        "schema_version": "1.0",
        "generated_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "total_files": len(records),
        "total_bytes": total_bytes,
        "files": records,
    }
    MANIFEST_PATH.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"[DONE] Wrote manifest ({len(records)} files, {total_bytes:,} bytes) to {MANIFEST_PATH}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
