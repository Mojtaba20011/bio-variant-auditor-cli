"""Shared pytest fixtures for bio-variant-auditor tests."""

from __future__ import annotations

import gzip
from pathlib import Path

import pytest

FIXTURES_DIR = Path(__file__).resolve().parents[1] / "data" / "fixtures"

CLEAN_HEADER = """##fileformat=VCFv4.2
##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">
##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depth">
##FORMAT=<ID=ADF,Number=R,Type=Integer,Description="Fwd allelic depth">
##FORMAT=<ID=ADR,Number=R,Type=Integer,Description="Rev allelic depth">
##FORMAT=<ID=F1R2,Number=R,Type=Integer,Description="F1R2 counts">
##FORMAT=<ID=F2R1,Number=R,Type=Integer,Description="F2R1 counts">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
"""


@pytest.fixture
def demo_vcf() -> Path:
    return FIXTURES_DIR / "demo_clinical.vcf"


@pytest.fixture
def demo_bed() -> Path:
    return FIXTURES_DIR / "demo_regions.bed"


@pytest.fixture
def demo_fasta() -> Path:
    return FIXTURES_DIR / "demo_mini_ref.fa"


@pytest.fixture
def write_vcf(tmp_path: Path):
    def _writer(name: str, body_lines: list[str], header: str = CLEAN_HEADER, gz: bool = False) -> Path:
        content = header + "\n".join(body_lines) + ("\n" if body_lines else "")
        p = tmp_path / name
        if gz:
            with gzip.open(p, "wt", encoding="utf-8", newline="\n") as fh:
                fh.write(content)
        else:
            p.write_text(content, encoding="utf-8")
        return p

    return _writer


@pytest.fixture
def write_bed(tmp_path: Path):
    def _writer(name: str, lines: list[str], gz: bool = False) -> Path:
        content = "\n".join(lines) + "\n"
        p = tmp_path / name
        if gz:
            with gzip.open(p, "wt", encoding="utf-8", newline="\n") as fh:
                fh.write(content)
        else:
            p.write_text(content, encoding="utf-8")
        return p

    return _writer
