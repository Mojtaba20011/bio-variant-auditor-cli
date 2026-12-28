"""Tests for VCF concordance diff engine (naive vs. normalized)."""

from __future__ import annotations

from pathlib import Path

from bio_variant_auditor.diff import diff_vcfs


def test_diff_rescues_chr_drift_and_unnormalized_indels(write_vcf, tmp_path: Path):
    vcf_a = write_vcf(
        "a.vcf",
        [
            "chr17\t105\t.\tGCT\tGAT\t99\tPASS\t.\tGT\t0/1",
            "chr17\t210\t.\tA\tG,T\t99\tPASS\t.\tGT\t1/2",
        ],
    )
    vcf_b = write_vcf(
        "b.vcf",
        [
            "17\t106\t.\tC\tA\t99\tPASS\t.\tGT\t0/1",
            "17\t210\t.\tA\tG\t99\tPASS\t.\tGT\t0/1",
            "17\t210\t.\tA\tT\t99\tPASS\t.\tGT\t0/1",
        ],
    )
    tsv = tmp_path / "diff.tsv"
    res = diff_vcfs(vcf_a, vcf_b, out_tsv=tsv)
    assert res.naive_shared == 0
    assert res.naive_jaccard == 0.0
    assert res.normalized_shared == 3
    assert res.normalized_jaccard == 1.0
    assert res.rescued_false_negatives == 3
    assert res.contig_drift_detected is True
    assert tsv.exists()


def test_diff_zero_false_merges_on_distinct_alleles(write_vcf):
    vcf_a = write_vcf(
        "da.vcf",
        [
            "chr17\t100\t.\tA\tG\t99\tPASS\t.\tGT\t0/1",
            "chr17\t101\t.\tC\tT\t99\tPASS\t.\tGT\t0/1",
        ],
    )
    vcf_b = write_vcf(
        "db.vcf",
        [
            "17\t100\t.\tA\tT\t99\tPASS\t.\tGT\t0/1",
            "17\t101\t.\tC\tG\t99\tPASS\t.\tGT\t0/1",
        ],
    )
    res = diff_vcfs(vcf_a, vcf_b)
    assert res.naive_shared == 0
    assert res.normalized_shared == 0
    assert res.rescued_false_negatives == 0
    assert res.normalized_jaccard == 0.0
