"""Fetch and SHA-256-verify GRCh38 benchmark datasets for bio-variant-auditor-cli.

Reuses verified local files from the sibling `clinical-variant-pseudogene-audit` repository
when present (to avoid re-downloading 347 MB), otherwise downloads directly from official
NCBI ClinVar / NIST GIAB HTTPS endpoints and verifies exact SHA-256 checksums.
"""

from __future__ import annotations

import hashlib
import json
import shutil
import urllib.request
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = REPO_ROOT / "data" / "raw"
SIBLING_RAW = REPO_ROOT.parent / "clinical-variant-pseudogene-audit" / "data" / "raw"

EXPECTED_FILES: list[dict[str, str | int]] = [
    {
        "name": "HG002_GRCh38_CMRG_smallvar_v1.00.vcf.gz",
        "kind": "vcf",
        "url": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/SmallVariant/HG002_GRCh38_CMRG_smallvar_v1.00.vcf.gz",
        "size_bytes": 231237,
        "sha256": "80f18efa283d953cfc615d30dd01b1ff80debcc46f52042b942da783acd48da2",
    },
    {
        "name": "HG002_GRCh38_CMRG_smallvar_v1.00.bed",
        "kind": "bed",
        "url": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/SmallVariant/HG002_GRCh38_CMRG_smallvar_v1.00.bed",
        "size_bytes": 61538,
        "sha256": "dc77803bb474802fd3213d2f3649076dc14675d3b3c0ae3284036be09d2813f7",
    },
    {
        "name": "GRCh38_segdups.bed.gz",
        "kind": "bed",
        "url": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.5/GRCh38@all/SegmentalDuplications/GRCh38_segdups.bed.gz",
        "size_bytes": 65098,
        "sha256": "09ac029a7d0d681a9f0ed6581a6bc10fc708a834bc3f91c46a9bef504f6055c5",
    },
    {
        "name": "GRCh38_lowmappabilityall.bed.gz",
        "kind": "bed",
        "url": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.5/GRCh38@all/Mappability/GRCh38_lowmappabilityall.bed.gz",
        "size_bytes": 4466466,
        "sha256": "593b1e126f9cc3d2bdeedc9ab2e61ea97fe2b21102db46d4607aa86ca0c897b0",
    },
    {
        "name": "HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz",
        "kind": "vcf",
        "url": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz",
        "size_bytes": 156252944,
        "sha256": "adb4d4a50048aa13353a06b84fcfcbca09a5d17525efaa4cea44f8822e81175c",
    },
    {
        "name": "HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed",
        "kind": "bed",
        "url": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed",
        "size_bytes": 11494021,
        "sha256": "fba9a57c36ec88e5d14ea3e259c8866c7935f4998d3ec0fa2d6c3962da5b5575",
    },
    {
        "name": "clinvar.vcf.gz",
        "kind": "vcf",
        "url": "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz",
        "size_bytes": 202509693,
        "sha256": "f87c25d84d3dbad0ff6e90df7e4b8bba0e11b5a145cdbdd824743689e8f2d1e3",
    },
]


def sha256_and_size(path: Path) -> tuple[str, int]:
    h = hashlib.sha256()
    total = 0
    with path.open("rb") as fh:
        while chunk := fh.read(1024 * 1024):
            h.update(chunk)
            total += len(chunk)
    return h.hexdigest(), total


def resolve_benchmark_files(copy_local: bool = False) -> dict[str, Path]:
    """Return verified paths for all 6 GRCh38 benchmark datasets."""
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    resolved: dict[str, Path] = {}
    manifest_entries: list[dict] = []

    for spec in EXPECTED_FILES:
        name = str(spec["name"])
        exp_sha = str(spec["sha256"])
        exp_sz = int(spec["size_bytes"])
        local_dest = RAW_DIR / name
        sibling_src = SIBLING_RAW / name

        if local_dest.exists():
            actual_path = local_dest
            source = "repo_data_raw"
        elif sibling_src.exists():
            if copy_local:
                shutil.copy2(sibling_src, local_dest)
                actual_path = local_dest
                source = "copied_from_project2_cache"
            else:
                actual_path = sibling_src
                source = "verified_sibling_project2_cache"
        else:
            urllib.request.urlretrieve(str(spec["url"]), local_dest)
            actual_path = local_dest
            source = "downloaded_https"

        sha, sz = sha256_and_size(actual_path)
        if sha != exp_sha or sz != exp_sz:
            raise RuntimeError(
                f"SHA-256 / size mismatch for {name}: got ({sha}, {sz}), expected ({exp_sha}, {exp_sz})"
            )
        resolved[name] = actual_path
        manifest_entries.append(
            {
                "name": name,
                "kind": spec["kind"],
                "url": spec["url"],
                "source": source,
                "resolved_path": str(actual_path),
                "size_bytes": sz,
                "sha256": sha,
                "verified": True,
            }
        )

    manifest_path = RAW_DIR / "download_manifest.json"
    manifest_path.write_text(
        json.dumps({"files": manifest_entries}, indent=2),
        encoding="utf-8",
    )
    return resolved


if __name__ == "__main__":
    paths = resolve_benchmark_files(copy_local=False)
    for k, v in paths.items():
        print(f"VERIFIED: {k} -> {v}")
