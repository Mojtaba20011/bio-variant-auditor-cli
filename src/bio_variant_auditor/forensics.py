"""Forensic sample QC, Fisher strand bias, FFPE/8-oxoG screening, and QG1–QG5 gates."""

from __future__ import annotations

import time
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.stats import fisher_exact

from bio_variant_auditor import __version__
from bio_variant_auditor.bed_io import BEDIndex
from bio_variant_auditor.models import (
    EXIT_CODE_MAP,
    AuditReport,
    AuditThresholds,
    GateResult,
    GateStatus,
    SampleSummary,
    StratificationSummary,
    VariantFlag,
)
from bio_variant_auditor.vcf_io import (
    is_unnormalized_allele,
    stream_vcf,
    validate_vcf,
)

TRANSITIONS = frozenset({("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")})
TRANSVERSIONS = frozenset(
    {("A", "C"), ("C", "A"), ("A", "T"), ("T", "A"), ("C", "G"), ("G", "C"), ("G", "T"), ("T", "G")}
)
COMPLEMENT = str.maketrans("ACGT", "TGCA")
FFPE_CLASSES = frozenset({("C", "T"), ("G", "A")})
OXOG_CLASSES = frozenset({("G", "T"), ("C", "A")})


def canonical_sub_class(ref: str, alt: str) -> str:
    """Collapse a single SNV into the 6 canonical pyrimidine substitution classes."""
    r, a = ref.upper(), alt.upper()
    if r in {"C", "T"}:
        return f"{r}>{a}"
    return f"{r.translate(COMPLEMENT)}>{a.translate(COMPLEMENT)}"


def _parse_int_tuple(raw: str | None) -> list[int] | None:
    if not raw or raw == ".":
        return None
    try:
        return [int(x) for x in raw.split(",")]
    except ValueError:
        return None


def _parse_single_int(raw: str | None) -> int | None:
    if not raw or raw == ".":
        return None
    try:
        return int(raw.split(",")[0])
    except ValueError:
        return None


def _extract_dp_and_vaf(info: dict[str, str], fmt: dict[str, str]) -> tuple[int | None, float | None]:
    dp = _parse_single_int(fmt.get("DP"))
    if dp is None:
        dp = _parse_single_int(info.get("DP"))

    vaf: float | None = None
    if (ad := _parse_int_tuple(fmt.get("AD"))) and len(ad) >= 2:
        total_ad = sum(ad)
        if total_ad > 0:
            vaf = ad[1] / total_ad
            if dp is None:
                dp = total_ad
    if vaf is None and (af_raw := fmt.get("AF") or info.get("AF")) and af_raw != ".":
        try:
            vaf = float(af_raw.split(",")[0])
        except ValueError:
            vaf = None
    return dp, vaf


def _extract_strand_counts(
    info: dict[str, str], fmt: dict[str, str]
) -> tuple[int, int, int, int] | None:
    """Extract (ref_fwd, ref_rev, alt_fwd, alt_rev) from FORMAT ADF/ADR or SB."""
    adf = _parse_int_tuple(fmt.get("ADF"))
    adr = _parse_int_tuple(fmt.get("ADR"))
    if adf and adr and len(adf) >= 2 and len(adr) >= 2:
        return adf[0], adr[0], adf[1], adr[1]

    sb = _parse_int_tuple(fmt.get("SB")) or _parse_int_tuple(info.get("SB"))
    if sb and len(sb) == 4:
        return sb[0], sb[1], sb[2], sb[3]
    return None


def _extract_orientation_skew(fmt: dict[str, str]) -> tuple[float | None, str | None]:
    """Compute alt-allele orientation skew from F1R2/F2R1 (0.5 balanced, 1.0 single-orientation)."""
    f1r2 = _parse_int_tuple(fmt.get("F1R2"))
    f2r1 = _parse_int_tuple(fmt.get("F2R1"))
    if f1r2 and f2r1 and len(f1r2) >= 2 and len(f2r1) >= 2:
        a1, a2 = f1r2[1], f2r1[1]
        tot = a1 + a2
        if tot > 0:
            return max(a1, a2) / tot, "orientation_F1R2_F2R1"
    return None, None


def compute_strand_bias(
    counts: tuple[int, int, int, int],
) -> tuple[float, float]:
    """Return (two_sided_fisher_p, alt_strand_skew) for (ref_fwd, ref_rev, alt_fwd, alt_rev)."""
    rf, rr, af, ar = counts
    alt_tot = af + ar
    if alt_tot == 0 or (rf + rr + af + ar) == 0:
        return 1.0, 0.5
    _, p_val = fisher_exact([[rf, rr], [af, ar]], alternative="two-sided")
    skew = max(af, ar) / alt_tot
    return float(p_val), float(skew)


def _worst_status(statuses: list[GateStatus]) -> GateStatus:
    if GateStatus.FAIL in statuses:
        return GateStatus.FAIL
    if GateStatus.WARN in statuses:
        return GateStatus.WARN
    return GateStatus.PASS


def _classify_gt(gt_raw: str | None) -> str:
    if not gt_raw or gt_raw in {".", "./.", ".|."}:
        return "missing"
    tokens = gt_raw.replace("|", "/").split("/")
    if any(t == "." for t in tokens):
        return "missing"
    uniq = set(tokens)
    if uniq == {"0"}:
        return "hom_ref"
    if len(uniq) == 1:
        return "hom_alt"
    return "het"


def audit_vcf(
    vcf_path: str | Path,
    bed_layers: dict[str, str | Path] | None = None,
    thresholds: AuditThresholds | None = None,
    contig_filter: set[str] | None = None,
    max_records: int | None = None,
    max_flagged: int = 2000,
) -> AuditReport:
    """Run full streaming forensic audit (QG1–QG5) on a VCF/VCF.GZ file."""
    t0 = time.perf_counter()
    th = thresholds or AuditThresholds()
    val = validate_vcf(vcf_path, contig_filter=contig_filter, max_records=max_records)

    if not Path(vcf_path).exists():
        empty_sum = SampleSummary()
        return AuditReport(
            tool_version=__version__,
            vcf_path=str(vcf_path),
            size_bytes=0,
            sha256="",
            thresholds=th,
            validation=val,
            sample_summary=empty_sum,
            gates=[
                GateResult(
                    gate_id="QG1_FORMAT_PROVENANCE",
                    title="Format & Provenance",
                    status=GateStatus.FAIL,
                    metric_value="missing file",
                    threshold="existing valid VCF",
                    detail=f"File not found: {vcf_path}",
                )
            ],
            overall_status=GateStatus.FAIL,
            exit_code=1,
            runtime_seconds=round(time.perf_counter() - t0, 4),
        )

    bed_indices: list[BEDIndex] = []
    if bed_layers:
        for label, bpath in bed_layers.items():
            bed_indices.append(
                BEDIndex.from_bed(bpath, label=label, contig_filter=contig_filter)
            )

    layer_hits = [0] * len(bed_indices)
    layer_mismatches = [0] * len(bed_indices)
    union_blindspot_pass = 0

    header, records = stream_vcf(vcf_path, contig_filter=contig_filter, max_records=max_records)
    sample_name = header.samples[0] if header.samples else None

    total = 0
    pass_count = 0
    non_pass_count = 0
    snv_count = 0
    indel_count = 0
    mnv_count = 0
    multiallelic_count = 0
    unnorm_count = 0
    ti = 0
    tv = 0
    het = 0
    hom_alt = 0
    hom_ref = 0
    missing_gt = 0
    dp_vals: list[int] = []
    vaf_vals: list[float] = []
    low_dp_pass = 0
    sb_pass = 0
    ffpe_count = 0
    oxog_count = 0
    artifact_unique_pass = 0
    evidence_modes: set[str] = set()
    spectrum: Counter[str] = Counter()
    flagged: list[VariantFlag] = []
    total_flagged = 0

    for rec in records:
        total += 1
        is_pass = rec.filt in {"PASS", "."}
        if is_pass:
            pass_count += 1
        else:
            non_pass_count += 1

        if len(rec.alts) > 1:
            multiallelic_count += 1
        if any(is_unnormalized_allele(rec.ref, a) for a in rec.alts):
            unnorm_count += 1

        alt0 = rec.alts[0] if rec.alts else "."
        r_up, a_up = rec.ref.upper(), alt0.upper()
        is_snv = (
            len(rec.alts) == 1
            and len(r_up) == 1
            and len(a_up) == 1
            and r_up in "ACGT"
            and a_up in "ACGT"
            and r_up != a_up
        )
        if is_snv:
            snv_count += 1
            pair = (r_up, a_up)
            if pair in TRANSITIONS:
                ti += 1
            elif pair in TRANSVERSIONS:
                tv += 1
            if is_pass:
                spectrum[canonical_sub_class(r_up, a_up)] += 1
        elif len(r_up) != len(a_up):
            indel_count += 1
        else:
            mnv_count += 1

        info = rec.parse_info()
        fmt = rec.parse_format_sample()

        if fmt:
            gt_cls = _classify_gt(fmt.get("GT"))
            if gt_cls == "het":
                het += 1
            elif gt_cls == "hom_alt":
                hom_alt += 1
            elif gt_cls == "hom_ref":
                hom_ref += 1
            else:
                missing_gt += 1

        dp, vaf = _extract_dp_and_vaf(info, fmt)
        if dp is not None and len(dp_vals) < 100_000:
            dp_vals.append(dp)
        if vaf is not None and len(vaf_vals) < 100_000:
            vaf_vals.append(vaf)

        rec_flags: list[str] = []
        rec_regions: list[str] = []
        sb_p: float | None = None
        alt_skew: float | None = None
        orient_skew: float | None = None
        ev_source: str | None = None

        if is_pass:
            if dp is not None and dp < th.min_dp:
                low_dp_pass += 1
                rec_flags.append("LOW_DP")

            if (sc := _extract_strand_counts(info, fmt)) is not None:
                sb_p, alt_skew = compute_strand_bias(sc)
                if sb_p < th.strand_bias_p and alt_skew >= th.strand_bias_skew:
                    sb_pass += 1
                    rec_flags.append("STRAND_BIAS")

            orient_skew, ev_source = _extract_orientation_skew(fmt)
            if ev_source is not None:
                evidence_modes.add(ev_source)
            elif alt_skew is not None:
                evidence_modes.add("strand_proxy")

            # Use F1R2/F2R1 orientation skew when present; otherwise strand-asymmetry proxy.
            bias_metric = orient_skew if orient_skew is not None else alt_skew
            used_mode = ev_source if ev_source is not None else ("strand_proxy" if alt_skew is not None else None)
            if is_snv and vaf is not None and bias_metric is not None and bias_metric >= th.strand_bias_skew:
                if (r_up, a_up) in FFPE_CLASSES and vaf <= th.ffpe_vaf_max:
                    ffpe_count += 1
                    rec_flags.append("FFPE_SUSPECT")
                    ev_source = used_mode
                elif (r_up, a_up) in OXOG_CLASSES and vaf <= th.oxog_vaf_max:
                    oxog_count += 1
                    rec_flags.append("OXOG_SUSPECT")
                    ev_source = used_mode

            if any(fl in {"STRAND_BIAS", "FFPE_SUSPECT", "OXOG_SUSPECT"} for fl in rec_flags):
                artifact_unique_pass += 1

            hit_any = False
            for i, bidx in enumerate(bed_indices):
                ov, mismatch = bidx.overlaps_vcf_span(rec.chrom, rec.pos, rec.ref)
                if mismatch:
                    layer_mismatches[i] += 1
                if ov:
                    hit_any = True
                    layer_hits[i] += 1
                    rec_regions.append(bidx.label)
                    rec_flags.append(f"BLINDSPOT:{bidx.label}")
            if hit_any:
                union_blindspot_pass += 1

        if rec_flags:
            total_flagged += 1
            if len(flagged) < max_flagged:
                flagged.append(
                    VariantFlag(
                        chrom=rec.chrom,
                        pos=rec.pos,
                        vid=rec.vid,
                        ref=rec.ref,
                        alt=",".join(rec.alts),
                        filter_status=rec.filt,
                        vaf=round(vaf, 4) if vaf is not None else None,
                        dp=dp,
                        strand_bias_p=float(f"{sb_p:.4e}") if sb_p is not None else None,
                        alt_strand_skew=round(alt_skew, 4) if alt_skew is not None else None,
                        orientation_skew=round(orient_skew, 4) if orient_skew is not None else None,
                        evidence_source=ev_source,
                        flags=rec_flags,
                        regions=rec_regions,
                    )
                )

    titv_ratio = round(ti / tv, 4) if tv > 0 else None
    het_hom_ratio = round(het / hom_alt, 4) if hom_alt > 0 else None
    gt_total = het + hom_alt + hom_ref + missing_gt
    missing_gt_rate = round(missing_gt / gt_total, 4) if gt_total > 0 else None

    if dp_vals:
        arr_dp = np.asarray(dp_vals, dtype=float)
        dp_p10, dp_p50, dp_p90 = (round(float(np.percentile(arr_dp, q)), 2) for q in (10, 50, 90))
    else:
        dp_p10 = dp_p50 = dp_p90 = None

    vaf_median = round(float(np.median(vaf_vals)), 4) if vaf_vals else None

    if not evidence_modes:
        ev_mode = "unavailable"
    elif evidence_modes == {"orientation_F1R2_F2R1"}:
        ev_mode = "orientation_F1R2_F2R1"
    elif evidence_modes == {"strand_proxy"}:
        ev_mode = "strand_proxy"
    else:
        ev_mode = "mixed"

    summary = SampleSummary(
        sample_name=sample_name,
        total_records=total,
        pass_records=pass_count,
        non_pass_records=non_pass_count,
        snv_records=snv_count,
        indel_records=indel_count,
        mnv_or_complex_records=mnv_count,
        multiallelic_records=multiallelic_count,
        unnormalized_alleles=unnorm_count,
        transitions=ti,
        transversions=tv,
        titv_ratio=titv_ratio,
        het_calls=het,
        hom_alt_calls=hom_alt,
        hom_ref_calls=hom_ref,
        missing_gt_calls=missing_gt,
        het_hom_ratio=het_hom_ratio,
        missing_gt_rate=missing_gt_rate,
        dp_p10=dp_p10,
        dp_p50=dp_p50,
        dp_p90=dp_p90,
        vaf_median=vaf_median,
        low_dp_pass_count=low_dp_pass,
        strand_bias_pass_count=sb_pass,
        ffpe_suspect_count=ffpe_count,
        oxog_suspect_count=oxog_count,
        artifact_evidence_mode=ev_mode,
        substitution_spectrum={
            k: spectrum.get(k, 0) for k in ("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")
        },
    )

    stratifications: list[StratificationSummary] = []
    for i, bidx in enumerate(bed_indices):
        rate = (layer_hits[i] / pass_count) if pass_count > 0 else 0.0
        stratifications.append(
            StratificationSummary(
                layer=bidx.label,
                bed_path=bidx.path,
                intervals_loaded=bidx.merged_interval_count,
                pass_variants_checked=pass_count,
                overlapping_pass_variants=layer_hits[i],
                overlap_rate=round(rate, 6),
                contig_prefix_mismatches=layer_mismatches[i],
            )
        )

    union_rate = (union_blindspot_pass / pass_count) if pass_count > 0 else 0.0

    # --- Evaluate QG1–QG5 ---
    gates: list[GateResult] = []

    # QG1
    gates.append(
        GateResult(
            gate_id="QG1_FORMAT_PROVENANCE",
            title="VCF Format & Provenance",
            status=val.status,
            metric_value=f"{val.fileformat or 'MISSING'} | malformed={val.malformed_records}",
            threshold="VCFv4.1–4.3, malformed=0",
            detail=f"SHA-256={val.sha256[:12]}…; {total:,} records checked; "
            f"non_monotonic={val.non_monotonic_events}.",
        )
    )

    # QG2
    unnorm_rate = (unnorm_count / total) if total > 0 else 0.0
    multi_rate = (multiallelic_count / total) if total > 0 else 0.0
    qg2_status = GateStatus.PASS
    if (
        val.contig_style == "mixed"
        or unnorm_rate > th.max_unnormalized_rate_warn
        or multi_rate > th.max_multiallelic_rate_warn
    ):
        qg2_status = GateStatus.WARN
    gates.append(
        GateResult(
            gate_id="QG2_CONTIG_NORMALIZATION",
            title="Contig & Allele Normalization",
            status=qg2_status,
            metric_value=(
                f"style={val.contig_style} | unnorm={unnorm_rate:.2%} | multi={multi_rate:.2%}"
            ),
            threshold=(
                f"unnorm<={th.max_unnormalized_rate_warn:.0%}, "
                f"multi<={th.max_multiallelic_rate_warn:.0%}"
            ),
            detail=(
                f"{unnorm_count:,} unnormalized and {multiallelic_count:,} multi-allelic sites. "
                "Run `bva normalize` before naive matching."
            ),
        )
    )

    # QG3
    qg3_issues: list[str] = []
    if (
        snv_count >= th.min_snvs_for_titv
        and titv_ratio is not None
        and not (th.titv_min <= titv_ratio <= th.titv_max)
    ):
        qg3_issues.append(f"Ti/Tv={titv_ratio:.2f} outside [{th.titv_min}, {th.titv_max}]")
    if missing_gt_rate is not None and missing_gt_rate > th.max_missing_gt_rate:
        qg3_issues.append(f"missing_GT={missing_gt_rate:.2%} > {th.max_missing_gt_rate:.0%}")
    qg3_status = GateStatus.WARN if qg3_issues else GateStatus.PASS
    titv_disp = f"{titv_ratio:.2f}" if titv_ratio is not None else "n/a"
    dp_disp = f"{dp_p50:.0f}" if dp_p50 is not None else "n/a"
    gates.append(
        GateResult(
            gate_id="QG3_SAMPLE_QC",
            title="Sample QC (Ti/Tv, Het/Hom, DP)",
            status=qg3_status,
            metric_value=f"Ti/Tv={titv_disp} | median_DP={dp_disp}",
            threshold=f"Ti/Tv in [{th.titv_min}, {th.titv_max}], miss_GT<={th.max_missing_gt_rate:.0%}",
            detail="; ".join(qg3_issues) if qg3_issues else "Sample QC within reference bounds.",
        )
    )

    # QG4 (count unique PASS records carrying any artifact flag — never double-count overlaps)
    artifact_rate = (artifact_unique_pass / pass_count) if pass_count > 0 else 0.0
    if ev_mode == "unavailable":
        qg4_status = GateStatus.PASS
        qg4_detail = "No strand/orientation fields (ADF/ADR/SB/F1R2/F2R1) present in VCF."
    elif artifact_rate >= th.max_artifact_rate_fail:
        qg4_status = GateStatus.FAIL
        qg4_detail = (
            f"unique={artifact_unique_pass}/{pass_count} (SB={sb_pass}, FFPE={ffpe_count}, "
            f"8-oxoG={oxog_count}; evidence={ev_mode}). Severe artifact burden in PASS calls."
        )
    elif artifact_rate >= th.max_artifact_rate_warn or artifact_unique_pass > 0:
        qg4_status = GateStatus.WARN
        qg4_detail = (
            f"unique={artifact_unique_pass}/{pass_count} (SB={sb_pass}, FFPE={ffpe_count}, "
            f"8-oxoG={oxog_count}; evidence={ev_mode}). Review flagged PASS records."
        )
    else:
        qg4_status = GateStatus.PASS
        qg4_detail = f"0 PASS strand/FFPE/8-oxoG artifacts flagged (evidence={ev_mode})."
    gates.append(
        GateResult(
            gate_id="QG4_ARTIFACT_SCREEN",
            title="PASS Artifact Screen (SB/FFPE/8-oxoG)",
            status=qg4_status,
            metric_value=(
                f"rate={artifact_rate:.2%} "
                f"(unique={artifact_unique_pass}; SB={sb_pass}, FFPE={ffpe_count}, 8-oxoG={oxog_count})"
            ),
            threshold=f"warn>={th.max_artifact_rate_warn:.0%}, fail>={th.max_artifact_rate_fail:.0%}",
            detail=qg4_detail,
        )
    )

    # QG5
    if not bed_indices:
        qg5_status = GateStatus.PASS
        qg5_detail = "No stratification BED layers supplied; QG5 skipped."
        qg5_metric = "no BEDs"
    else:
        qg5_metric = f"union_blindspot={union_rate:.2%} ({union_blindspot_pass:,}/{pass_count:,})"
        if union_rate >= th.max_blindspot_rate_fail:
            qg5_status = GateStatus.FAIL
        elif union_rate >= th.max_blindspot_rate_warn:
            qg5_status = GateStatus.WARN
        else:
            qg5_status = GateStatus.PASS
        mismatch_tot = sum(layer_mismatches)
        qg5_detail = (
            f"Exact 0-based half-open overlap across {len(bed_indices)} BED layer(s); "
            f"contig_prefix_mismatches={mismatch_tot:,}."
        )
    gates.append(
        GateResult(
            gate_id="QG5_STRATIFICATION_RISK",
            title="BED Blind-Spot Stratification",
            status=qg5_status,
            metric_value=qg5_metric,
            threshold=(
                f"warn>={th.max_blindspot_rate_warn:.0%}, fail>={th.max_blindspot_rate_fail:.0%}"
            ),
            detail=qg5_detail,
        )
    )

    overall = _worst_status([g.status for g in gates])
    return AuditReport(
        tool_version=__version__,
        vcf_path=str(vcf_path),
        size_bytes=val.size_bytes,
        sha256=val.sha256,
        normalization_mode="trimmed_only",
        thresholds=th,
        validation=val,
        sample_summary=summary,
        stratifications=stratifications,
        union_blindspot_pass_count=union_blindspot_pass,
        union_blindspot_pass_rate=round(union_rate, 6),
        gates=gates,
        flagged_variants=flagged,
        total_flagged_count=total_flagged,
        flagged_truncated=total_flagged > max_flagged,
        runtime_seconds=round(time.perf_counter() - t0, 4),
        overall_status=overall,
        exit_code=EXIT_CODE_MAP[overall],
    )
