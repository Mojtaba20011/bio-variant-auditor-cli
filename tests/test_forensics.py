"""Tests for forensic QC, Fisher strand bias, FFPE/8-oxoG, and QG1–QG5 gates."""

from __future__ import annotations

from bio_variant_auditor.forensics import (
    audit_vcf,
    canonical_sub_class,
    compute_strand_bias,
)
from bio_variant_auditor.models import AuditThresholds, GateStatus


def test_canonical_sub_class_pyrimidine_collapse():
    assert canonical_sub_class("C", "T") == "C>T"
    assert canonical_sub_class("G", "A") == "C>T"
    assert canonical_sub_class("G", "T") == "C>A"
    assert canonical_sub_class("C", "A") == "C>A"
    assert canonical_sub_class("A", "G") == "T>C"


def test_compute_strand_bias_balanced_vs_skewed():
    p_bal, skew_bal = compute_strand_bias((50, 50, 50, 50))
    assert p_bal > 0.99
    assert skew_bal == 0.5

    p_skew, skew_skew = compute_strand_bias((50, 50, 20, 0))
    assert p_skew < 1e-4
    assert skew_skew == 1.0


def test_audit_detects_ffpe_oxog_and_strand_bias_in_demo(demo_vcf, demo_bed):
    rep = audit_vcf(demo_vcf, bed_layers={"DemoTrap": demo_bed})
    s = rep.sample_summary
    assert s.total_records == 12
    assert s.pass_records == 12
    assert s.ffpe_suspect_count == 1
    assert s.oxog_suspect_count == 1
    assert s.strand_bias_pass_count >= 1
    assert s.artifact_evidence_mode == "orientation_F1R2_F2R1"
    assert rep.union_blindspot_pass_count == 3
    assert rep.overall_status == GateStatus.FAIL
    assert rep.exit_code == 1


def test_audit_clean_negative_control_passes(write_vcf, write_bed):
    body = [
        f"chr10\t{100 + i * 50}\t.\t{'A' if i % 2 == 0 else 'C'}\t{'G' if i % 2 == 0 else 'T'}\t99\tPASS\tDP=80\tGT:DP:AD:ADF:ADR:F1R2:F2R1\t0/1:80:40,40:20,20:20,20:20,20:20,20"
        for i in range(25)
    ]
    p = write_vcf("clean_neg.vcf", body)
    b = write_bed("far.bed", ["chr10\t90000\t90500"])
    rep = audit_vcf(p, bed_layers={"Far": b}, thresholds=AuditThresholds(titv_min=1.5, titv_max=100.0))
    # All 25 are transitions -> override titv_max to focus on artifact & blindspot PASS
    assert rep.sample_summary.strand_bias_pass_count == 0
    assert rep.sample_summary.ffpe_suspect_count == 0
    assert rep.sample_summary.oxog_suspect_count == 0
    assert rep.union_blindspot_pass_count == 0
    assert rep.overall_status == GateStatus.PASS
    assert rep.exit_code == 0


def test_audit_strand_proxy_mode_when_no_f1r2(write_vcf):
    p = write_vcf(
        "proxy.vcf",
        [
            "chr17\t350\t.\tC\tT\t80\tPASS\tDP=100\tGT:DP:AD:ADF:ADR\t0/1:100:94,6:47,6:47,0",
        ],
    )
    rep = audit_vcf(p)
    assert rep.sample_summary.ffpe_suspect_count == 1
    assert rep.sample_summary.artifact_evidence_mode == "strand_proxy"
    assert rep.flagged_variants[0].evidence_source == "strand_proxy"


def test_audit_non_pass_records_excluded_from_artifact_flags(write_vcf):
    p = write_vcf(
        "filtered.vcf",
        [
            "chr17\t350\t.\tC\tT\t80\torientation\tDP=100\tGT:DP:AD:ADF:ADR\t0/1:100:94,6:47,6:47,0",
        ],
    )
    rep = audit_vcf(p)
    assert rep.sample_summary.non_pass_records == 1
    assert rep.sample_summary.ffpe_suspect_count == 0
    assert rep.sample_summary.strand_bias_pass_count == 0


def test_audit_sb_tuple_fallback(write_vcf):
    p = write_vcf(
        "sb_tuple.vcf",
        [
            "chr17\t400\t.\tG\tT\t80\tPASS\tDP=100;SB=46,46,8,0\tGT:DP:AD\t0/1:100:92,8",
        ],
    )
    rep = audit_vcf(p)
    assert rep.sample_summary.oxog_suspect_count == 1
    assert rep.sample_summary.strand_bias_pass_count == 1
    assert rep.sample_summary.artifact_evidence_mode == "strand_proxy"
    # Verify QG4 counts unique PASS variants (1/1 = 100%, never double-counted as 2/1 = 200%)
    qg4 = next(g for g in rep.gates if g.gate_id == "QG4_ARTIFACT_SCREEN")
    assert "rate=100.00%" in qg4.metric_value
    assert "unique=1" in qg4.metric_value


def test_audit_low_dp_flag(write_vcf):
    p = write_vcf(
        "lowdp.vcf",
        [
            "chr10\t100\t.\tA\tG\t60\tPASS\tDP=8\tGT:DP:AD\t0/1:8:4,4",
        ],
    )
    rep = audit_vcf(p)
    assert rep.sample_summary.low_dp_pass_count == 1
    assert "LOW_DP" in rep.flagged_variants[0].flags


def test_audit_het_hom_and_missing_gt_warn(write_vcf):
    body = [
        "chr10\t100\t.\tA\tG\t99\tPASS\tDP=50\tGT:DP\t0/1:50",
        "chr10\t200\t.\tC\tT\t99\tPASS\tDP=50\tGT:DP\t1/1:50",
        "chr10\t300\t.\tG\tA\t99\tPASS\tDP=50\tGT:DP\t./.:50",
    ]
    p = write_vcf("gt.vcf", body)
    rep = audit_vcf(p)
    assert rep.sample_summary.het_calls == 1
    assert rep.sample_summary.hom_alt_calls == 1
    assert rep.sample_summary.missing_gt_calls == 1
    assert rep.sample_summary.het_hom_ratio == 1.0
    qg3 = next(g for g in rep.gates if g.gate_id == "QG3_SAMPLE_QC")
    assert qg3.status == GateStatus.WARN


def test_audit_blindspot_fail_threshold(write_vcf, write_bed):
    p = write_vcf("bs.vcf", ["chr17\t105\t.\tA\tG\t99\tPASS\tDP=50\tGT:DP\t0/1:50"])
    b = write_bed("trap.bed", ["chr17\t100\t120"])
    rep = audit_vcf(p, bed_layers={"LowMap": b})
    qg5 = next(g for g in rep.gates if g.gate_id == "QG5_STRATIFICATION_RISK")
    assert qg5.status == GateStatus.FAIL
    assert rep.exit_code == 1


def test_audit_no_format_columns_clinvar_style(write_vcf):
    hdr = "##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    p = write_vcf("sites.vcf", ["17\t43044295\trs1\tG\tA\t.\t.\tCLNSIG=Pathogenic"], header=hdr)
    rep = audit_vcf(p)
    assert rep.sample_summary.artifact_evidence_mode == "unavailable"
    assert rep.sample_summary.pass_records == 1
    assert rep.overall_status == GateStatus.PASS

