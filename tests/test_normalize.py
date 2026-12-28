"""Tests for Tan et al. (2015) allele normalization and multi-allelic splitting."""

from __future__ import annotations

from pathlib import Path

from bio_variant_auditor.normalize import (
    ReferenceFASTA,
    normalize_allele,
    normalize_vcf_file,
)


def test_right_and_left_trim_without_fasta():
    na = normalize_allele("chr17", 105, "GCT", "GAT")
    assert na.pos == 106
    assert na.ref == "C"
    assert na.alt == "A"
    assert na.right_trimmed is True
    assert na.left_trimmed is True
    assert na.left_aligned_fasta is False


def test_deletion_trailing_padding_trimmed():
    na = normalize_allele("chr17", 100, "ATCG", "AG")
    assert na.pos == 100
    assert na.ref == "ATC"
    assert na.alt == "A"
    assert na.right_trimmed is True


def test_symbolic_allele_unchanged():
    na = normalize_allele("chr17", 500, "A", "<DEL>")
    assert (na.pos, na.ref, na.alt) == (500, "A", "<DEL>")


def test_fasta_left_alignment_inside_homopolymer(demo_fasta: Path):
    # >chr17 sequence: ACGTACGTACAAAAACGT...
    # Positions 1-based: 1..10 = ACGTACGTAC, 11..15 = AAAAA, 16 = C
    ref = ReferenceFASTA.from_fasta(demo_fasta)
    # Deleting 'A' at pos 15 (ref=AA at 14-15 -> A) should left-align to pos 10 (CA -> C)
    na = normalize_allele("chr17", 14, "AA", "A", ref_fasta=ref)
    assert na.pos == 10
    assert na.ref == "CA"
    assert na.alt == "C"
    assert na.left_aligned_fasta is True


def test_normalize_vcf_splits_multiallelic_and_remaps_fields(write_vcf, tmp_path: Path):
    p = write_vcf(
        "multi.vcf",
        [
            "chr17\t210\trs1\tGCT\tGAT,GTT\t99\tPASS\tDP=120;AF=0.30,0.25;AC=1,2\tGT:DP:AD:ADF:ADR\t1/2:120:54,36,30:27,18,15:27,18,15",
        ],
    )
    out = tmp_path / "norm.vcf"
    stats = normalize_vcf_file(p, out, split_multiallelic=True)

    assert stats.input_records == 1
    assert stats.output_records == 2
    assert stats.multiallelic_sites_split == 1
    assert stats.normalization_mode == "trimmed_only"
    assert stats.sha256_input != stats.sha256_output

    lines = [ln for ln in out.read_text(encoding="utf-8").splitlines() if not ln.startswith("#")]
    assert len(lines) == 2
    assert lines[0].split("\t")[1:5] == ["211", "rs1", "C", "A"]
    assert "AF=0.30" in lines[0]
    assert "AC=1" in lines[0]
    assert "1/.:120:54,36:27,18:27,18" in lines[0]
    assert lines[1].split("\t")[1:5] == ["211", "rs1", "C", "T"]
    assert "AF=0.25" in lines[1]
    assert "AC=2" in lines[1]
    assert "./1:120:54,30:27,15:27,15" in lines[1]


def test_normalize_idempotent(write_vcf, tmp_path: Path):
    p = write_vcf(
        "raw.vcf",
        ["chr17\t105\trs1\tGCT\tGAT\t99\tPASS\tDP=50\tGT:DP\t0/1:50"],
    )
    out1 = tmp_path / "n1.vcf"
    out2 = tmp_path / "n2.vcf"
    normalize_vcf_file(p, out1)
    s2 = normalize_vcf_file(out1, out2)
    assert s2.alleles_right_trimmed == 0
    assert s2.alleles_left_trimmed == 0
    assert s2.alleles_unchanged == 1
