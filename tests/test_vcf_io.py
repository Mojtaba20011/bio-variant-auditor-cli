"""Tests for streaming VCF/VCF.GZ parsing and validation."""

from __future__ import annotations

from pathlib import Path

from bio_variant_auditor.models import GateStatus
from bio_variant_auditor.vcf_io import (
    canonicalize_contig,
    classify_contig_style,
    is_unnormalized_allele,
    stream_vcf,
    validate_vcf,
)


def test_validate_vcf_v42_clean(write_vcf):
    p = write_vcf(
        "clean.vcf",
        [
            "chr17\t100\t.\tA\tG\t99\tPASS\tDP=50\tGT:DP\t0/1:50",
            "chr17\t200\t.\tC\tT\t99\tPASS\tDP=60\tGT:DP\t0/1:60",
        ],
    )
    rep = validate_vcf(p)
    assert rep.status == GateStatus.PASS
    assert rep.exit_code == 0
    assert rep.fileformat == "VCFv4.2"
    assert rep.fileformat_supported is True
    assert rep.total_records == 2
    assert rep.malformed_records == 0
    assert rep.contig_style == "chr_prefixed"
    assert len(rep.sha256) == 64


def test_validate_vcf_v41_bare_contigs_gzipped(write_vcf):
    hdr = "##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    p = write_vcf(
        "clinvar_like.vcf.gz",
        [
            "17\t43044295\trs1\tG\tA\t.\t.\tCLNSIG=Pathogenic",
            "10\t87863113\trs2\tC\tT\t.\t.\tCLNSIG=Benign",
        ],
        header=hdr,
        gz=True,
    )
    rep = validate_vcf(p)
    assert rep.status == GateStatus.PASS
    assert rep.fileformat == "VCFv4.1"
    assert rep.fileformat_supported is True
    assert rep.contig_style == "bare"
    assert rep.total_records == 2


def test_validate_detects_missing_header(tmp_path: Path):
    p = tmp_path / "no_hdr.vcf"
    p.write_text("chr1\t10\t.\tA\tG\t50\tPASS\t.\n", encoding="utf-8")
    rep = validate_vcf(p)
    assert rep.status == GateStatus.FAIL
    assert rep.exit_code == 1
    assert not rep.has_chrom_header
    assert any("fileformat" in e for e in rep.errors)


def test_validate_detects_malformed_record(write_vcf):
    p = write_vcf(
        "bad.vcf",
        [
            "chr1\tnotanint\t.\tA\tG\t50\tPASS\t.\tGT\t0/1",
            "chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1",
        ],
    )
    rep = validate_vcf(p)
    assert rep.status == GateStatus.FAIL
    assert rep.malformed_records == 1
    assert rep.total_records == 1


def test_validate_warns_non_monotonic_and_mixed_contigs(write_vcf):
    p = write_vcf(
        "mixed.vcf",
        [
            "chr17\t500\t.\tA\tG\t99\tPASS\t.\tGT\t0/1",
            "chr17\t100\t.\tC\tT\t99\tPASS\t.\tGT\t0/1",
            "10\t200\t.\tG\tA\t99\tPASS\t.\tGT\t0/1",
        ],
    )
    rep = validate_vcf(p)
    assert rep.status == GateStatus.WARN
    assert rep.exit_code == 2
    assert rep.non_monotonic_events == 1
    assert rep.contig_style == "mixed"


def test_validate_missing_file(tmp_path: Path):
    rep = validate_vcf(tmp_path / "does_not_exist.vcf")
    assert rep.status == GateStatus.FAIL
    assert rep.exit_code == 1


def test_stream_vcf_contig_filter_and_max_records(write_vcf):
    p = write_vcf(
        "multi.vcf",
        [
            "chr1\t10\t.\tA\tG\t99\tPASS\t.\tGT\t0/1",
            "chr17\t20\t.\tC\tT\t99\tPASS\t.\tGT\t0/1",
            "17\t30\t.\tG\tA\t99\tPASS\t.\tGT\t0/1",
            "chr10\t40\t.\tT\tC\t99\tPASS\t.\tGT\t0/1",
        ],
    )
    _, it = stream_vcf(p, contig_filter={"chr17"}, max_records=1)
    recs = list(it)
    assert len(recs) == 1
    assert recs[0].pos == 20


def test_validate_accepts_monomorphic_empty_alt(write_vcf):
    hdr = "##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    p = write_vcf("mono.vcf", ["17\t100\t.\tA\t.\t.\t.\t."], header=hdr)
    rep = validate_vcf(p)
    assert rep.status == GateStatus.PASS
    assert rep.malformed_records == 0
    assert rep.total_records == 1


def test_helpers_canonicalize_and_unnormalized():
    assert canonicalize_contig("chr17") == "17"
    assert canonicalize_contig("chrM") == "MT"
    assert canonicalize_contig("chrx") == "X"
    assert classify_contig_style({"chr1", "2"}) == "mixed"
    assert is_unnormalized_allele("GCT", "GAT") is True
    assert is_unnormalized_allele("A", "G") is False
    assert is_unnormalized_allele("AT", "A") is False


def test_infer_genome_build_from_headers():
    from bio_variant_auditor.vcf_io import infer_genome_build

    assert infer_genome_build("GRCh38.fa", {}, set()) == "GRCh38"
    assert infer_genome_build("hg19.fa", {}, set()) == "GRCh37"
    assert infer_genome_build(None, {"17": 83257441}, set()) == "GRCh38"
    assert infer_genome_build(None, {"17": 81195210}, set()) == "GRCh37"
    assert infer_genome_build(None, {}, set()) == "unknown"


def test_validate_detects_sample_column_mismatch(write_vcf):
    hdr = (
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
    )
    p = write_vcf("bad_cols.vcf", ["chr17\t100\t.\tA\tG\t99\tPASS\t.\tGT\t0/1"], header=hdr)
    rep = validate_vcf(p)
    assert rep.status == GateStatus.FAIL
    assert rep.sample_column_mismatches == 1
    assert rep.malformed_records == 1

