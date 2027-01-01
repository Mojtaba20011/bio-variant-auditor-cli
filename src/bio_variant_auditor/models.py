"""Pydantic v2 schemas and quality-gate definitions for bio-variant-auditor."""

from __future__ import annotations

from enum import StrEnum
from typing import Literal

from pydantic import BaseModel, Field


class GateStatus(StrEnum):
    """Deterministic quality-gate verdict."""

    PASS = "PASS"
    NOT_ASSESSED = "NOT_ASSESSED"
    WARN = "WARN"
    FAIL = "FAIL"


EXIT_CODE_MAP: dict[GateStatus, int] = {
    GateStatus.PASS: 0,
    GateStatus.NOT_ASSESSED: 0,
    GateStatus.WARN: 2,
    GateStatus.FAIL: 1,
}


class AuditThresholds(BaseModel):
    """Configurable thresholds driving QG1–QG5 forensic gates."""

    min_dp: int = Field(default=20, ge=1)
    min_vaf: float = Field(default=0.05, ge=0.0, le=1.0)
    strand_bias_p: float = Field(default=0.01, gt=0.0, le=1.0)
    strand_bias_skew: float = Field(default=0.90, ge=0.5, le=1.0)
    ffpe_vaf_max: float = Field(default=0.10, ge=0.0, le=1.0)
    oxog_vaf_max: float = Field(default=0.10, ge=0.0, le=1.0)
    titv_min: float = Field(default=1.8, ge=0.0)
    titv_max: float = Field(default=3.5, ge=0.0)
    max_missing_gt_rate: float = Field(default=0.05, ge=0.0, le=1.0)
    max_blindspot_rate_warn: float = Field(default=0.05, ge=0.0, le=1.0)
    max_blindspot_rate_fail: float = Field(default=0.25, ge=0.0, le=1.0)
    max_artifact_rate_warn: float = Field(default=0.01, ge=0.0, le=1.0)
    max_artifact_rate_fail: float = Field(default=0.10, ge=0.0, le=1.0)
    max_unnormalized_rate_warn: float = Field(default=0.01, ge=0.0, le=1.0)
    max_multiallelic_rate_warn: float = Field(default=0.05, ge=0.0, le=1.0)
    min_snvs_for_titv: int = Field(default=20, ge=1)


class VCFValidationReport(BaseModel):
    """Summary returned by `bva validate`."""

    path: str
    size_bytes: int
    sha256: str
    fileformat: str | None = None
    fileformat_supported: bool = False
    has_chrom_header: bool = False
    reference_header: str | None = None
    detected_genome_build: Literal["GRCh38", "GRCh37", "unknown"] = "unknown"
    samples: list[str] = Field(default_factory=list)
    total_records: int = 0
    malformed_records: int = 0
    sample_column_mismatches: int = 0
    non_monotonic_events: int = 0
    contig_style: Literal["chr_prefixed", "bare", "mixed", "empty"] = "empty"
    unique_contigs: list[str] = Field(default_factory=list)
    multiallelic_records: int = 0
    unnormalized_alleles: int = 0
    duplicate_positions: int = 0
    warnings: list[str] = Field(default_factory=list)
    errors: list[str] = Field(default_factory=list)
    status: GateStatus = GateStatus.PASS

    @property
    def exit_code(self) -> int:
        return EXIT_CODE_MAP[self.status]


class GateResult(BaseModel):
    """Individual quality-gate verdict (QG1–QG5)."""

    gate_id: str
    title: str
    status: GateStatus
    metric_value: str
    threshold: str
    detail: str


class VariantFlag(BaseModel):
    """Flagged variant record produced by forensic screening."""

    chrom: str
    pos: int
    vid: str
    ref: str
    alt: str
    filter_status: str
    vaf: float | None = None
    dp: int | None = None
    strand_bias_p: float | None = None
    alt_strand_skew: float | None = None
    orientation_skew: float | None = None
    evidence_source: str | None = None
    flags: list[str] = Field(default_factory=list)
    regions: list[str] = Field(default_factory=list)


class SampleSummary(BaseModel):
    """Sample-level QC summary metrics."""

    sample_name: str | None = None
    total_records: int = 0
    pass_records: int = 0
    non_pass_records: int = 0
    snv_records: int = 0
    indel_records: int = 0
    mnv_or_complex_records: int = 0
    multiallelic_records: int = 0
    unnormalized_alleles: int = 0
    transitions: int = 0
    transversions: int = 0
    titv_ratio: float | None = None
    het_calls: int = 0
    hom_alt_calls: int = 0
    hom_ref_calls: int = 0
    missing_gt_calls: int = 0
    het_hom_ratio: float | None = None
    missing_gt_rate: float | None = None
    dp_p10: float | None = None
    dp_p50: float | None = None
    dp_p90: float | None = None
    vaf_median: float | None = None
    dp_total_observed: int = 0
    dp_sample_n: int = 0
    dp_sampling_method: Literal["exact", "reservoir_100k", "unavailable"] = "unavailable"
    vaf_sampling_method: Literal["exact", "reservoir_100k", "unavailable"] = "unavailable"
    low_dp_pass_count: int = 0
    low_vaf_pass_count: int = 0
    strand_bias_pass_count: int = 0
    ffpe_suspect_count: int = 0
    oxog_suspect_count: int = 0
    artifact_evidence_mode: Literal[
        "orientation_F1R2_F2R1", "strand_proxy", "mixed", "unavailable"
    ] = "unavailable"
    substitution_spectrum: dict[str, int] = Field(default_factory=dict)


class StratificationSummary(BaseModel):
    """Per-BED-layer overlap metrics across PASS variants."""

    layer: str
    bed_path: str
    intervals_loaded: int
    pass_variants_checked: int
    overlapping_pass_variants: int
    overlap_rate: float
    contig_prefix_mismatches: int = 0


class AuditReport(BaseModel):
    """Complete audit report emitted by `bva audit`."""

    tool_version: str = "1.1.0"
    vcf_path: str
    size_bytes: int
    sha256: str
    normalization_mode: Literal["trimmed_only", "left_aligned_fasta"] = "trimmed_only"
    strict_gates: bool = False
    not_assessed_gates: list[str] = Field(default_factory=list)
    thresholds: AuditThresholds = Field(default_factory=AuditThresholds)
    validation: VCFValidationReport
    sample_summary: SampleSummary
    stratifications: list[StratificationSummary] = Field(default_factory=list)
    union_blindspot_pass_count: int = 0
    union_blindspot_pass_rate: float = 0.0
    gates: list[GateResult] = Field(default_factory=list)
    flagged_variants: list[VariantFlag] = Field(default_factory=list)
    total_flagged_count: int = 0
    flagged_truncated: bool = False
    runtime_seconds: float = 0.0
    overall_status: GateStatus = GateStatus.PASS
    exit_code: int = 0


class NormalizationStats(BaseModel):
    """Summary metrics emitted by `bva normalize`."""

    input_path: str
    output_path: str
    normalization_mode: Literal["trimmed_only", "left_aligned_fasta"]
    fasta_access_mode: Literal["none", "fai_indexed", "in_memory"] = "none"
    ref_mismatch_policy: Literal["error", "skip", "warn"] = "error"
    ref_mismatch_records: int = 0
    split_multiallelic: bool
    samples_processed: int = 0
    input_records: int
    output_records: int
    multiallelic_sites_split: int
    alleles_right_trimmed: int
    alleles_left_trimmed: int
    alleles_left_aligned_fasta: int
    alleles_unchanged: int
    number_g_fields_remapped: int = 0
    unremappable_fields_cleared: int = 0
    warnings: list[str] = Field(default_factory=list)
    sha256_input: str
    sha256_output: str


class DiffSummary(BaseModel):
    """Comparison summary emitted by `bva diff`."""

    vcf_a: str
    vcf_b: str
    sha256_a: str
    sha256_b: str
    records_a: int
    records_b: int
    biallelic_alleles_a: int
    biallelic_alleles_b: int
    naive_shared: int
    naive_only_a: int
    naive_only_b: int
    naive_jaccard: float
    normalized_shared: int
    normalized_only_a: int
    normalized_only_b: int
    normalized_jaccard: float
    rescued_false_negatives: int
    representation_mismatches_recovered: int = 0
    contig_drift_detected: bool
    contig_style_a: str
    contig_style_b: str
    genome_build_a: str = "unknown"
    genome_build_b: str = "unknown"
    genome_build_mismatch: bool = False
    genome_build_warning: str | None = None
    normalization_mode: Literal["trimmed_only", "left_aligned_fasta"] = "trimmed_only"
