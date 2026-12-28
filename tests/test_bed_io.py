"""Exact 0-based half-open BED boundary tests (anti off-by-one)."""

from __future__ import annotations

from bio_variant_auditor.bed_io import BEDIndex


def test_bed_exact_snv_boundaries(write_bed):
    # BED [100, 105) covers 0-based bases 100,101,102,103,104 -> 1-based VCF POS 101..105
    p = write_bed("b.bed", ["chr17\t100\t105"])
    idx = BEDIndex.from_bed(p, label="Test")

    assert idx.overlaps_vcf_span("chr17", 100, "A") == (False, False)  # 0-based 99
    assert idx.overlaps_vcf_span("chr17", 101, "A") == (True, False)   # 0-based 100
    assert idx.overlaps_vcf_span("chr17", 105, "A") == (True, False)   # 0-based 104
    assert idx.overlaps_vcf_span("chr17", 106, "A") == (False, False)  # 0-based 105


def test_bed_exact_deletion_span_overlap(write_bed):
    # BED [200, 205) -> 1-based 201..205. Deletion at POS 198, REF=ACGTT (198..202) overlaps!
    p = write_bed("del.bed", ["chr17\t200\t205"])
    idx = BEDIndex.from_bed(p, label="Del")

    assert idx.overlaps_vcf_span("chr17", 198, "ACGTT") == (True, False)
    assert idx.overlaps_vcf_span("chr17", 196, "ACGTT") == (False, False)  # 196..200 -> 0-based [195,200)


def test_bed_merges_overlapping_and_adjacent_intervals(write_bed):
    p = write_bed(
        "merge.bed",
        [
            "chr10\t50\t100",
            "chr10\t80\t120",
            "chr10\t120\t150",
            "chr10\t200\t210",
        ],
    )
    idx = BEDIndex.from_bed(p, label="Merged")
    assert idx.raw_interval_count == 4
    assert idx.merged_interval_count == 2
    assert idx.total_bp == 110


def test_bed_tracks_chr_prefix_mismatch(write_bed):
    p = write_bed("chr_bed.bed", ["chr17\t100\t200"])
    idx = BEDIndex.from_bed(p, label="LowMap")

    ov, mismatch = idx.overlaps_vcf_span("17", 150, "A")
    assert ov is True
    assert mismatch is True


def test_bed_gzipped_and_comments(write_bed):
    p = write_bed(
        "gz.bed.gz",
        [
            "# comment line",
            "track name=demo",
            "chr1\t10\t20",
        ],
        gz=True,
    )
    idx = BEDIndex.from_bed(p, label="GZ")
    assert idx.merged_interval_count == 1
    assert idx.overlaps_vcf_span("chr1", 15, "C") == (True, False)
