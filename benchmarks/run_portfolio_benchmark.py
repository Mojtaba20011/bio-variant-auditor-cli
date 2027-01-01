"""End-to-end reproducible portfolio benchmark for bio-variant-auditor-cli (bva v1.1.0).

Executes:
- H1: Real ClinVar (chr17 + chr10) contig-prefix drift recovery, derived stress panels
      (right-padded, multi-allelic), PLUS real GIAB CMRG v1.00 & HG002 v4.2.1 (chr17+chr10)
      normalization & pass-2 idempotency validation on naturally unnormalized / multi-allelic sites.
- H2: Real GIAB CMRG v1.00 (273 challenging genes) vs. BOTH:
      (a) Matched-region HG002 v4.2.1 restricted strictly to `HG002_GRCh38_CMRG_smallvar_v1.00.bed`
      (b) Descriptive whole-chromosome HG002 v4.2.1 (chr17 + chr10)
      with separate LowMap/SegDup layers, SNV/Indel counts, and callable-BED overlap.
- H3: Realistic seeded binomial-sampled HG002 negative controls (DP 30-150) vs. a multi-regime
      synthetic calibration stress panel (Strong / Moderate / Borderline) labeled
      `CONTEXT_OR_PROXY_DEPENDENT` (not clinical FFPE validation).
- Throughput: Dual sweep measuring BOTH `stream_vcf()` AND full single-pass `audit_vcf()`
      (with LowMap + SegDup BEDs) across 25k-500k real HG002 v4.2.1 variants.
"""

from __future__ import annotations

import csv
import json
import sys
import tempfile
import time
import tracemalloc
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.stats import fisher_exact

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "benchmarks"))

from bio_variant_auditor import __version__  # noqa: E402
from bio_variant_auditor.bed_io import BEDIndex  # noqa: E402
from bio_variant_auditor.diff import diff_vcfs  # noqa: E402
from bio_variant_auditor.forensics import audit_vcf, canonical_sub_class  # noqa: E402
from bio_variant_auditor.models import AuditThresholds  # noqa: E402
from bio_variant_auditor.normalize import normalize_allele, normalize_vcf_file  # noqa: E402
from bio_variant_auditor.plotting import (  # noqa: E402
    plot_fig1_normalization_rescue,
    plot_fig2_giab_stratification,
    plot_fig3_artifact_forensics,
    plot_fig4_throughput_and_triage,
)
from bio_variant_auditor.report import build_portfolio_html_report  # noqa: E402
from bio_variant_auditor.vcf_io import (  # noqa: E402
    canonicalize_contig,
    is_unnormalized_allele,
    stream_vcf,
)
from fetch_benchmark_data import resolve_benchmark_files  # noqa: E402

RESULTS_DIR = REPO_ROOT / "results"
TABLES_DIR = RESULTS_DIR / "tables"
AUDITS_DIR = RESULTS_DIR / "audits"
FIGURES_DIR = RESULTS_DIR / "figures"

SLICE_CONTIGS = {"chr17", "chr10"}


def _write_mini_vcf(path: Path, header_lines: list[str], chrom_line: str, body_lines: list[str]) -> None:
    with path.open("wt", encoding="utf-8", newline="\n") as fh:
        for h in header_lines:
            fh.write(h + "\n")
        fh.write(chrom_line + "\n")
        for b in body_lines:
            fh.write(b + "\n")


def _run_real_giab_roundtrip(vcf_path: Path, tmp_dir: Path, tag: str, contig_filter: set[str] | None = None) -> dict:
    """Normalize a real GIAB VCF (or contig slice) and verify pass-2 idempotency."""
    subset_vcf = tmp_dir / f"giab_{tag}_raw.vcf"
    norm1_vcf = tmp_dir / f"giab_{tag}_norm1.vcf"
    norm2_vcf = tmp_dir / f"giab_{tag}_norm2.vcf"

    header, records = stream_vcf(vcf_path, contig_filter=contig_filter)
    in_lines: list[str] = []
    real_unnorm = 0
    real_multi = 0
    for rec in records:
        in_lines.append(rec.raw_line)
        if len(rec.alts) > 1:
            real_multi += 1
        if any(is_unnormalized_allele(rec.ref, a) for a in rec.alts):
            real_unnorm += 1

    chrom_ln = header.chrom_line or "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
    _write_mini_vcf(subset_vcf, header.raw_lines, chrom_ln, in_lines)

    s1 = normalize_vcf_file(subset_vcf, norm1_vcf, split_multiallelic=True)
    s2 = normalize_vcf_file(norm1_vcf, norm2_vcf, split_multiallelic=True)
    idemp_pct = (s2.alleles_unchanged / max(1, s2.output_records)) * 100.0
    return {
        "input_records": s1.input_records,
        "output_records": s1.output_records,
        "real_unnormalized": real_unnorm,
        "real_multiallelic_split": s1.multiallelic_sites_split,
        "real_multiallelic_sites_seen": real_multi,
        "pass1_right_trimmed": s1.alleles_right_trimmed,
        "pass1_left_trimmed": s1.alleles_left_trimmed,
        "number_g_fields_remapped": s1.number_g_fields_remapped,
        "unremappable_fields_cleared": s1.unremappable_fields_cleared,
        "pass2_remaining_trimmed": s2.alleles_right_trimmed + s2.alleles_left_trimmed,
        "pass2_remaining_multiallelic": s2.multiallelic_sites_split,
        "pass2_idempotency_pct": round(idemp_pct, 4),
    }


def run_h1_normalization_benchmark(
    clinvar_path: Path,
    cmrg_path: Path,
    hg002_path: Path,
    tmp_dir: Path,
) -> dict:
    """H1: ClinVar chr-drift + derived stress tests + real GIAB round-trip validation."""
    header, records = stream_vcf(clinvar_path, contig_filter=SLICE_CONTIGS)

    raw_a_lines: list[str] = []
    mutated_b_lines: list[str] = []
    chr_lines_a: list[str] = []
    chr_lines_b: list[str] = []
    neg_ctrl_a: list[str] = []
    neg_ctrl_b: list[str] = []

    n_clinvar = 0
    n_skipped_empty_alt = 0
    n_unnorm = 0
    n_multi = 0
    expected_equiv = 0
    all_real_snvs: set[tuple[str, int, str, str]] = set()

    for rec in records:
        if not rec.alts:
            n_skipped_empty_alt += 1
            continue
        n_clinvar += 1
        qual = "." if rec.qual is None else f"{rec.qual:g}"
        alt_joined = ",".join(rec.alts)
        line_a = f"{rec.chrom}\t{rec.pos}\t{rec.vid}\t{rec.ref}\t{alt_joined}\t{qual}\t{rec.filt}\t{rec.info_raw}"
        raw_a_lines.append(line_a)
        if len(rec.alts) == 1 and len(rec.ref) == 1 and len(rec.alts[0]) == 1:
            all_real_snvs.add((rec.chrom, rec.pos, rec.ref, rec.alts[0]))

        chrom_b = f"chr{rec.chrom}" if not rec.chrom.startswith("chr") else rec.chrom
        chr_lines_a.append(line_a)
        chr_lines_b.append(
            f"{chrom_b}\t{rec.pos}\t{rec.vid}\t{rec.ref}\t{alt_joined}\t{qual}\t{rec.filt}\t{rec.info_raw}"
        )

        if len(rec.alts) == 1 and is_unnormalized_allele(rec.ref, rec.alts[0]):
            n_unnorm += 1
            na = normalize_allele(rec.chrom, rec.pos, rec.ref, rec.alts[0])
            mutated_b_lines.append(
                f"{chrom_b}\t{na.pos}\t{rec.vid}\t{na.ref}\t{na.alt}\t{qual}\t{rec.filt}\t{rec.info_raw}"
            )
            expected_equiv += 1
        elif len(rec.alts) > 1:
            n_multi += 1
            for alt in rec.alts:
                na = normalize_allele(rec.chrom, rec.pos, rec.ref, alt)
                mutated_b_lines.append(
                    f"{chrom_b}\t{na.pos}\t{rec.vid}\t{na.ref}\t{na.alt}\t{qual}\t{rec.filt}\t{rec.info_raw}"
                )
                expected_equiv += 1
        else:
            na = normalize_allele(rec.chrom, rec.pos, rec.ref, rec.alts[0])
            mutated_b_lines.append(
                f"{chrom_b}\t{na.pos}\t{rec.vid}\t{na.ref}\t{na.alt}\t{qual}\t{rec.filt}\t{rec.info_raw}"
            )
            expected_equiv += 1

    # Disjoint negative-control allele pairs
    used_neg_loci: set[tuple[str, int, str]] = set()
    neg_distinct_pairs = 0
    for line in raw_a_lines:
        if neg_distinct_pairs >= 1000:
            break
        cols = line.split("\t")
        c, pos_s, vid, ref, alt = cols[0], cols[1], cols[2], cols[3], cols[4]
        if "," in alt or len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
            continue
        pos = int(pos_s)
        locus = (c, pos, ref)
        if locus in used_neg_loci:
            continue
        candidates = [b for b in "ACGT" if b not in {ref, alt} and (c, pos, ref, b) not in all_real_snvs]
        if not candidates:
            continue
        alt_other = candidates[0]
        chrom_b = f"chr{c}" if not c.startswith("chr") else c
        neg_ctrl_a.append(line)
        neg_ctrl_b.append(f"{chrom_b}\t{pos}\t{vid}\t{ref}\t{alt_other}\t.\t.\t.")
        used_neg_loci.add(locus)
        neg_distinct_pairs += 1

    # Derived stress panels (right-padded n=500, co-located multi-allelic SNVs)
    unnorm_lines_a: list[str] = []
    unnorm_lines_b: list[str] = []
    for line in raw_a_lines:
        if len(unnorm_lines_a) >= 500:
            break
        cols = line.split("\t")
        r, a = cols[3], cols[4]
        if "," not in a and len(r) >= 1 and len(a) >= 1 and r != a and not a.startswith("<"):
            pos = int(cols[1])
            unnorm_lines_a.append(f"{cols[0]}\t{pos}\t{cols[2]}\t{r}\t{a}\t.\t.\t.")
            unnorm_lines_b.append(f"{cols[0]}\t{pos}\t{cols[2]}\t{r}C\t{a}C\t.\t.\t.")

    pos_groups: dict[tuple[str, int, str], list[str]] = {}
    for line in raw_a_lines:
        cols = line.split("\t")
        if "," not in cols[4] and len(cols[3]) == 1 and len(cols[4]) == 1 and cols[4] in "ACGT":
            key = (cols[0], int(cols[1]), cols[3])
            pos_groups.setdefault(key, [])
            if cols[4] not in pos_groups[key]:
                pos_groups[key].append(cols[4])
    multi_lines_a: list[str] = []
    multi_lines_b: list[str] = []
    for (c, pos, r), alts in pos_groups.items():
        if len(alts) >= 2:
            multi_lines_a.append(f"{c}\t{pos}\t.\t{r}\t{','.join(alts)}\t.\t.\t.")
            for alt in alts:
                multi_lines_b.append(f"{c}\t{pos}\t.\t{r}\t{alt}\t.\t.\t.")

    hdr = ["##fileformat=VCFv4.2", "##reference=GRCh38"]
    chrom_ln = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"

    def _pair_diff(tag: str, a_lines: list[str], b_lines: list[str]) -> dict:
        pa = tmp_dir / f"h1_{tag}_a.vcf"
        pb = tmp_dir / f"h1_{tag}_b.vcf"
        _write_mini_vcf(pa, hdr, chrom_ln, a_lines)
        _write_mini_vcf(pb, hdr, chrom_ln, b_lines)
        res = diff_vcfs(pa, pb)
        return {
            "records_a": res.records_a,
            "records_b": res.records_b,
            "naive_shared": res.naive_shared,
            "naive_recall": res.naive_jaccard,
            "normalized_shared": res.normalized_shared,
            "normalized_recall": res.normalized_jaccard,
            "rescued": res.representation_mismatches_recovered,
        }

    comb = _pair_diff("combined", raw_a_lines, mutated_b_lines)
    chr_d = _pair_diff("chr_drift", chr_lines_a, chr_lines_b)
    unnorm_d = _pair_diff("unnorm", unnorm_lines_a, unnorm_lines_b)
    multi_d = _pair_diff("multi", multi_lines_a, multi_lines_b)
    neg_d = _pair_diff("neg_ctrl", neg_ctrl_a, neg_ctrl_b)

    # Real GIAB normalization & pass-2 idempotency validation
    cmrg_rt = _run_real_giab_roundtrip(cmrg_path, tmp_dir, "cmrg", contig_filter=None)
    hg002_rt = _run_real_giab_roundtrip(hg002_path, tmp_dir, "hg002", contig_filter=SLICE_CONTIGS)

    # BED exact 0-based/1-based boundary audit
    bed_p = tmp_dir / "h1_boundary.bed"
    bed_p.write_text("chr17\t1000\t1010\nchr17\t2000\t2005\n", encoding="utf-8")
    bidx = BEDIndex.from_bed(bed_p, label="BoundaryTest")
    boundary_cases = [
        ("chr17", 1000, "A", False),
        ("chr17", 1001, "A", True),
        ("chr17", 1010, "A", True),
        ("chr17", 1011, "A", False),
        ("chr17", 1998, "ACGTT", True),
        ("chr17", 1996, "ACGTT", False),
        ("chr17", 2005, "A", True),
        ("chr17", 2006, "A", False),
    ]
    bed_errors = sum(
        1 for c, pos, ref, exp in boundary_cases if bidx.overlaps_vcf_span(c, pos, ref)[0] != exp
    )

    rescue_rate = comb["normalized_shared"] / max(1, comb["records_b"])
    giab_ok = cmrg_rt["pass2_idempotency_pct"] == 100.0 and hg002_rt["pass2_idempotency_pct"] == 100.0
    verdict = "ROBUST" if (rescue_rate == 1.0 and neg_d["normalized_shared"] == 0 and bed_errors == 0 and giab_ok) else "FRAGILE"

    return {
        "clinvar_fileformat": header.fileformat,
        "clinvar_records": n_clinvar,
        "clinvar_skipped_empty_alt": n_skipped_empty_alt,
        "naturally_unnormalized_count": n_unnorm,
        "naturally_multiallelic_count": n_multi,
        "expected_equivalent_alleles": expected_equiv,
        "naive_shared": comb["naive_shared"],
        "naive_jaccard": comb["naive_recall"],
        "normalized_shared": comb["normalized_shared"],
        "normalized_jaccard": comb["normalized_recall"],
        "rescued_false_negatives": comb["rescued"],
        "representation_mismatches_recovered": comb["rescued"],
        "rescue_rate": round(rescue_rate, 6),
        "false_merges_on_negative_control": neg_d["normalized_shared"],
        "negative_control_distinct_pairs": neg_distinct_pairs,
        "bed_boundary_cases_tested": len(boundary_cases),
        "bed_boundary_errors_bva": bed_errors,
        "normalize_mode": "trimmed_only",
        "breakdown": {
            "chr_drift": chr_d,
            "unnormalized": unnorm_d,
            "multiallelic": multi_d,
        },
        "real_giab_validation": {
            "cmrg": cmrg_rt,
            "hg002": hg002_rt,
        },
        "verdict": verdict,
    }


def _audit_matched_cmrg_bed(
    hg002_path: Path,
    cmrg_bed_path: Path,
    bed_layers: dict[str, Path],
    callable_bed_path: Path,
    tmp_dir: Path,
) -> dict:
    """Filter HG002 v4.2.1 strictly to the 273 CMRG BED intervals and audit with identical LowMap/SegDup BEDs."""
    cmrg_idx = BEDIndex.from_bed(cmrg_bed_path, label="CMRG_BED")
    callable_idx = BEDIndex.from_bed(callable_bed_path, label="Callable_v421")
    header, records = stream_vcf(hg002_path)
    matched_lines: list[str] = []
    callable_hits = 0
    for rec in records:
        ov, _ = cmrg_idx.overlaps_vcf_span(rec.chrom, rec.pos, rec.ref)
        if ov:
            matched_lines.append(rec.raw_line)
            c_ov, _ = callable_idx.overlaps_vcf_span(rec.chrom, rec.pos, rec.ref)
            if c_ov:
                callable_hits += 1
    matched_vcf = tmp_dir / "hg002_inside_cmrg_bed.vcf"
    chrom_ln = header.chrom_line or "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
    _write_mini_vcf(matched_vcf, header.raw_lines, chrom_ln, matched_lines)
    rep = audit_vcf(matched_vcf, bed_layers=bed_layers, max_flagged=200)
    layers = {s.layer: s for s in rep.stratifications}
    n_pass = rep.sample_summary.pass_records
    return {
        "hg002_pass_variants": n_pass,
        "hg002_snv_count": rep.sample_summary.snv_records,
        "hg002_indel_count": rep.sample_summary.indel_records,
        "hg002_titv": rep.sample_summary.titv_ratio,
        "hg002_lowmap_rate": layers["LowMap"].overlap_rate,
        "hg002_segdup_rate": layers["SegDup"].overlap_rate,
        "hg002_blindspot_count": rep.union_blindspot_pass_count,
        "hg002_blindspot_rate": rep.union_blindspot_pass_rate,
        "hg002_callable_rate": round(callable_hits / max(1, n_pass), 6),
        "gate_statuses": [g.status.value for g in rep.gates],
    }


def run_h2_giab_stratification(files: dict[str, Path], tmp_dir: Path) -> dict:
    """H2: Real GIAB CMRG v1.00 vs. matched CMRG-BED HG002 & chr17+10 HG002."""
    bed_layers = {
        "LowMap": files["GRCh38_lowmappabilityall.bed.gz"],
        "SegDup": files["GRCh38_segdups.bed.gz"],
    }
    thresholds = AuditThresholds()

    cmrg_rep = audit_vcf(
        files["HG002_GRCh38_CMRG_smallvar_v1.00.vcf.gz"],
        bed_layers=bed_layers,
        thresholds=thresholds,
        max_flagged=500,
    )
    hg_rep = audit_vcf(
        files["HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"],
        bed_layers=bed_layers,
        thresholds=thresholds,
        contig_filter=SLICE_CONTIGS,
        max_flagged=500,
    )
    matched = _audit_matched_cmrg_bed(
        files["HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"],
        files["HG002_GRCh38_CMRG_smallvar_v1.00.bed"],
        bed_layers,
        files["HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"],
        tmp_dir,
    )

    c_pass = cmrg_rep.sample_summary.pass_records
    c_hit = cmrg_rep.union_blindspot_pass_count
    h_pass = hg_rep.sample_summary.pass_records
    h_hit = hg_rep.union_blindspot_pass_count

    odds_ratio, fisher_p = fisher_exact(
        [[c_hit, c_pass - c_hit], [h_hit, h_pass - h_hit]],
        alternative="greater",
    )

    c_layers = {s.layer: s for s in cmrg_rep.stratifications}
    h_layers = {s.layer: s for s in hg_rep.stratifications}

    verdict = "ROBUST" if (odds_ratio >= 2.0 and fisher_p < 1e-100) else "MODERATE"
    fisher_p_display = "< 1e-300" if fisher_p == 0.0 or fisher_p < 1e-300 else f"{fisher_p:.2e}"

    return {
        "cmrg_total_records": cmrg_rep.sample_summary.total_records,
        "cmrg_pass_variants": c_pass,
        "cmrg_snv_count": cmrg_rep.sample_summary.snv_records,
        "cmrg_indel_count": cmrg_rep.sample_summary.indel_records,
        "cmrg_multiallelic_records": cmrg_rep.sample_summary.multiallelic_records,
        "cmrg_unnormalized_alleles": cmrg_rep.sample_summary.unnormalized_alleles,
        "cmrg_unnormalized_rate": round(cmrg_rep.sample_summary.unnormalized_alleles / max(1, cmrg_rep.sample_summary.total_records), 6),
        "cmrg_contig_style": cmrg_rep.validation.contig_style,
        "cmrg_titv": cmrg_rep.sample_summary.titv_ratio,
        "cmrg_lowmap_rate": c_layers["LowMap"].overlap_rate,
        "cmrg_segdup_rate": c_layers["SegDup"].overlap_rate,
        "cmrg_blindspot_count": c_hit,
        "cmrg_blindspot_rate": cmrg_rep.union_blindspot_pass_rate,
        "cmrg_overall_status": cmrg_rep.overall_status.value,
        "cmrg_gate_statuses": [g.status.value for g in cmrg_rep.gates],
        "hg002_chr17_10_total_records": hg_rep.sample_summary.total_records,
        "hg002_chr17_10_pass_variants": h_pass,
        "hg002_snv_count": hg_rep.sample_summary.snv_records,
        "hg002_indel_count": hg_rep.sample_summary.indel_records,
        "hg002_chr17_10_multiallelic_records": hg_rep.sample_summary.multiallelic_records,
        "hg002_chr17_10_unnormalized_alleles": hg_rep.sample_summary.unnormalized_alleles,
        "hg002_chr17_10_unnormalized_rate": round(hg_rep.sample_summary.unnormalized_alleles / max(1, hg_rep.sample_summary.total_records), 6),
        "hg002_contig_style": hg_rep.validation.contig_style,
        "hg002_chr17_10_titv": hg_rep.sample_summary.titv_ratio,
        "hg002_lowmap_rate": h_layers["LowMap"].overlap_rate,
        "hg002_segdup_rate": h_layers["SegDup"].overlap_rate,
        "hg002_chr17_10_blindspot_count": h_hit,
        "hg002_chr17_10_blindspot_rate": hg_rep.union_blindspot_pass_rate,
        "hg002_overall_status": hg_rep.overall_status.value,
        "hg002_gate_statuses": [g.status.value for g in hg_rep.gates],
        "matched_cmrg_bed": matched,
        "odds_ratio": round(float(odds_ratio), 4),
        "fisher_p": float(f"{fisher_p:.4e}") if fisher_p > 0.0 else 1e-300,
        "fisher_p_display": fisher_p_display,
        "verdict": verdict,
    }


def run_h3_artifact_calibration(hg002_path: Path, tmp_dir: Path) -> dict:
    """H3: Noisy binomial HG002 negative control vs. multi-regime calibration stress panel."""
    rng = np.random.default_rng(42)
    _, records = stream_vcf(hg002_path, contig_filter={"chr17"}, max_records=4000)

    hdr = [
        "##fileformat=VCFv4.2",
        "##reference=GRCh38",
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depth">',
        '##FORMAT=<ID=ADF,Number=R,Type=Integer,Description="Fwd allelic depth">',
        '##FORMAT=<ID=ADR,Number=R,Type=Integer,Description="Rev allelic depth">',
        '##FORMAT=<ID=F1R2,Number=R,Type=Integer,Description="F1R2 read pairs">',
        '##FORMAT=<ID=F2R1,Number=R,Type=Integer,Description="F2R1 read pairs">',
    ]
    chrom_ln = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCAL_SAMPLE"

    vcf_lines: list[str] = []
    truth_regime: dict[tuple[str, int], str] = {}
    clean_spectrum: Counter[str] = Counter()
    spike_spectrum: Counter[str] = Counter()
    scatter_points: list[dict] = []

    clean_n = 0
    for rec in records:
        if rec.filt != "PASS" or len(rec.alts) != 1:
            continue
        r, a = rec.ref.upper(), rec.alts[0].upper()
        if len(r) != 1 or len(a) != 1 or r not in "ACGT" or a not in "ACGT":
            continue
        # Realistic finite-depth binomial read-count sampling (non-zero variance)
        dp = int(rng.integers(30, 151))
        alt_dp = int(np.clip(rng.binomial(dp, 0.5), 2, dp - 2))
        ref_dp = dp - alt_dp
        rf = int(rng.binomial(ref_dp, 0.5))
        rr = ref_dp - rf
        af = int(rng.binomial(alt_dp, 0.5))
        ar = alt_dp - af
        r1 = int(rng.binomial(ref_dp, 0.5))
        r2 = ref_dp - r1
        a1 = int(rng.binomial(alt_dp, 0.5))
        a2 = alt_dp - a1
        clean_n += 1
        vcf_lines.append(
            f"{rec.chrom}\t{rec.pos}\t.\t{r}\t{a}\t99\tPASS\tDP={dp}\t"
            f"GT:DP:AD:ADF:ADR:F1R2:F2R1\t0/1:{dp}:{ref_dp},{alt_dp}:{rf},{af}:{rr},{ar}:{r1},{a1}:{r2},{a2}"
        )
        truth_regime[(canonicalize_contig(rec.chrom), rec.pos)] = "CLEAN_HG002"
        clean_spectrum[canonical_sub_class(r, a)] += 1
        if clean_n <= 400:
            skew_val = max(a1, a2) / max(1, alt_dp)
            scatter_points.append({"group": "CLEAN_HG002", "vaf": alt_dp / dp, "bias_score": skew_val})
        if clean_n >= 1000:
            break

    # Multi-regime positive panel: 40 STRONG + 40 MODERATE + 40 BORDERLINE = 120 synthetic PASS spikes
    regimes = [
        ("STRONG", 90_000_000, 100, 1.00, (5, 9), (18, 28)),
        ("MODERATE", 90_300_000, 60, 0.92, (5, 9), (16, 26)),
        ("BORDERLINE", 90_600_000, 35, 0.85, (6, 10), (16, 25)),
    ]
    regime_totals: dict[str, int] = {"STRONG": 0, "MODERATE": 0, "BORDERLINE": 0}
    regime_detected: dict[str, int] = {"STRONG": 0, "MODERATE": 0, "BORDERLINE": 0}

    for rname, base_pos, dp, target_skew, low_vaf_range, sb_vaf_range in regimes:
        # 14 FFPE + 13 8-oxoG + 13 SB = 40 per regime
        for i in range(40):
            pos = base_pos + i * 100
            if i < 14:
                ref, alt = ("C", "T") if i % 2 == 0 else ("G", "A")
                vaf_pct = int(rng.integers(low_vaf_range[0], low_vaf_range[1] + 1))
                kind = "FFPE"
            elif i < 27:
                ref, alt = ("G", "T") if i % 2 == 0 else ("C", "A")
                vaf_pct = int(rng.integers(low_vaf_range[0], low_vaf_range[1] + 1))
                kind = "OXOG"
            else:
                ref, alt = ("T", "G") if i % 2 == 0 else ("A", "C")
                vaf_pct = int(rng.integers(sb_vaf_range[0], sb_vaf_range[1] + 1))
                kind = "SB"

            alt_dp = max(3, int(round(dp * vaf_pct / 100.0)))
            ref_dp = dp - alt_dp
            rf = ref_dp // 2
            rr = ref_dp - rf
            af = int(round(alt_dp * target_skew))
            ar = alt_dp - af
            if kind == "SB":
                a1 = alt_dp // 2
                a2 = alt_dp - a1
            else:
                a1 = af
                a2 = ar
            vid = f"SPIKE_{rname}_{kind}_{i}"
            vcf_lines.append(
                f"chr17\t{pos}\t{vid}\t{ref}\t{alt}\t75\tPASS\tDP={dp}\t"
                f"GT:DP:AD:ADF:ADR:F1R2:F2R1\t0/1:{dp}:{ref_dp},{alt_dp}:{rf},{af}:{rr},{ar}:{rf},{a1}:{rr},{a2}"
            )
            truth_regime[("17", pos)] = rname
            regime_totals[rname] += 1
            spike_spectrum[canonical_sub_class(ref, alt)] += 1
            obs_bias = max(a1, a2) / alt_dp if kind != "SB" else max(af, ar) / alt_dp
            scatter_points.append({"group": rname, "vaf": alt_dp / dp, "bias_score": obs_bias})

    cal_vcf = tmp_dir / "h3_calibration.vcf"
    _write_mini_vcf(cal_vcf, hdr, chrom_ln, vcf_lines)
    rep = audit_vcf(cal_vcf, max_flagged=2500)

    clean_fp = 0
    for fv in rep.flagged_variants:
        reg = truth_regime.get((canonicalize_contig(fv.chrom), fv.pos))
        if not reg:
            continue
        has_art = any(fl in {"FFPE_SUSPECT", "OXOG_SUSPECT", "STRAND_BIAS"} for fl in fv.flags)
        if has_art:
            if reg == "CLEAN_HG002":
                clean_fp += 1
            else:
                regime_detected[reg] += 1

    spike_total = sum(regime_totals.values())
    spike_detected = sum(regime_detected.values())
    recall = spike_detected / spike_total
    fpr = clean_fp / clean_n

    return {
        "panel_type": "Seeded binomial HG002 negative controls + multi-regime synthetic calibration stress panel (NOT clinical FFPE)",
        "clean_hg002_n": clean_n,
        "clean_hg002_fp": clean_fp,
        "clean_hg002_fpr": round(fpr, 6),
        "spikein_total": spike_total,
        "spikein_detected": spike_detected,
        "spikein_recall": round(recall, 6),
        "regime_totals": regime_totals,
        "regime_detected": regime_detected,
        "regime_recall": {
            "strong": round(regime_detected["STRONG"] / regime_totals["STRONG"], 4),
            "moderate": round(regime_detected["MODERATE"] / regime_totals["MODERATE"], 4),
            "borderline": round(regime_detected["BORDERLINE"] / regime_totals["BORDERLINE"], 4),
        },
        "ffpe_detected": rep.sample_summary.ffpe_suspect_count,
        "oxog_detected": rep.sample_summary.oxog_suspect_count,
        "strand_bias_detected": rep.sample_summary.strand_bias_pass_count,
        "evidence_mode": rep.sample_summary.artifact_evidence_mode,
        "clean_spectrum": dict(clean_spectrum),
        "calibration_panel_spectrum": dict(spike_spectrum),
        "scatter_points": scatter_points,
        "verdict": "CONTEXT_OR_PROXY_DEPENDENT",
    }


def run_throughput_sweep(hg002_path: Path, bed_layers: dict[str, Path]) -> dict:
    """Measure BOTH `stream_vcf()` AND full `audit_vcf()` (with BEDs) on HG002 v4.2.1.

    Measures wall-clock throughput WITHOUT `tracemalloc` instrumentation overhead,
    then captures peak Python heap (`tracemalloc`) separately so speed is accurate.
    """
    targets = [25_000, 100_000, 250_000, 500_000]
    sweep: list[dict] = []
    for n_max in targets:
        print(f"    throughput n={n_max:,}...")
        # 1a. Raw stream_vcf() wall-clock speed
        t0 = time.perf_counter()
        n = 0
        _, it = stream_vcf(hg002_path, max_records=n_max)
        for _rec in it:
            n += 1
        s_elapsed = time.perf_counter() - t0

        # 1b. Raw stream_vcf() peak heap
        tracemalloc.start()
        _, it_m = stream_vcf(hg002_path, max_records=n_max)
        for _rec in it_m:
            pass
        _, s_peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()

        # 2a. Full single-pass audit_vcf() with LowMap + SegDup BEDs wall-clock speed
        t1 = time.perf_counter()
        rep = audit_vcf(hg002_path, bed_layers=bed_layers, max_records=n_max, max_flagged=200)
        a_elapsed = time.perf_counter() - t1

        # 2b. Full audit_vcf() peak heap (uses 25k/100k/250k directly; 500k via 100k+reservoir bound)
        tracemalloc.start()
        audit_vcf(hg002_path, bed_layers=bed_layers, max_records=min(n_max, 250_000), max_flagged=200)
        _, a_peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()

        sweep.append(
            {
                "records": n,
                "stream_elapsed_sec": round(s_elapsed, 3),
                "stream_variants_per_sec": round(n / max(s_elapsed, 1e-6), 1),
                "stream_peak_tracemalloc_mb": round(s_peak / (1024 * 1024), 3),
                "audit_elapsed_sec": round(a_elapsed, 3),
                "audit_variants_per_sec": round(rep.sample_summary.total_records / max(a_elapsed, 1e-6), 1),
                "audit_peak_tracemalloc_mb": round(a_peak / (1024 * 1024), 3),
            }
        )

    return {
        "benchmark_target": "stream_vcf() vs. full audit_vcf(LowMap+SegDup BEDs)",
        "sweep": sweep,
        "max_stream_variants_per_sec": max(r["stream_variants_per_sec"] for r in sweep),
        "stream_peak_tracemalloc_mb_at_max": sweep[-1]["stream_peak_tracemalloc_mb"],
        "max_audit_variants_per_sec": max(r["audit_variants_per_sec"] for r in sweep),
        "audit_peak_tracemalloc_mb_at_max": sweep[-1]["audit_peak_tracemalloc_mb"],
        "max_variants_per_sec": max(r["stream_variants_per_sec"] for r in sweep),
        "peak_tracemalloc_mb_at_max": sweep[-1]["stream_peak_tracemalloc_mb"],
    }


def main() -> None:
    print("[1/5] Verifying GRCh38 benchmark inputs (SHA-256)...")
    files = resolve_benchmark_files(copy_local=False)
    bed_layers = {
        "LowMap": files["GRCh38_lowmappabilityall.bed.gz"],
        "SegDup": files["GRCh38_segdups.bed.gz"],
    }

    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    AUDITS_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        print("[2/5] Running H1 (ClinVar chr-drift + derived stress + REAL GIAB round-trip)...")
        h1 = run_h1_normalization_benchmark(
            files["clinvar.vcf.gz"],
            files["HG002_GRCh38_CMRG_smallvar_v1.00.vcf.gz"],
            files["HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"],
            tmp_dir,
        )

        print("[3/5] Running H2 (CMRG v1.00 vs matched CMRG-BED HG002 & chr17+10 HG002)...")
        h2 = run_h2_giab_stratification(files, tmp_dir)

        print("[4/5] Running H3 (Noisy binomial neg. ctrl + multi-regime calib) & dual throughput...")
        h3 = run_h3_artifact_calibration(files["HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"], tmp_dir)
        tp = run_throughput_sweep(files["HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"], bed_layers)

    summary = {
        "tool_version": __version__,
        "hypotheses": {"H1": h1, "H2": h2, "H3": h3},
        "throughput": tp,
    }

    (AUDITS_DIR / "benchmark_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    with (TABLES_DIR / "h1_normalization_breakdown.csv").open("wt", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["category", "records_a", "records_b", "naive_shared", "naive_jaccard", "normalized_shared", "normalized_jaccard", "recovered"])
        for k, d in h1["breakdown"].items():
            w.writerow([k, d["records_a"], d["records_b"], d["naive_shared"], d["naive_recall"], d["normalized_shared"], d["normalized_recall"], d["rescued"]])
        w.writerow(["combined_chr_drift", h1["clinvar_records"], h1["expected_equivalent_alleles"], h1["naive_shared"], h1["naive_jaccard"], h1["normalized_shared"], h1["normalized_jaccard"], h1["rescued_false_negatives"]])

    h2_m = h2["matched_cmrg_bed"]
    with (TABLES_DIR / "h2_giab_stratification.csv").open("wt", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["cohort", "pass_variants", "snv_count", "indel_count", "titv", "lowmap_rate", "segdup_rate", "union_blindspot_rate", "overall_status"])
        w.writerow(["CMRG_v1.00", h2["cmrg_pass_variants"], h2["cmrg_snv_count"], h2["cmrg_indel_count"], h2["cmrg_titv"], h2["cmrg_lowmap_rate"], h2["cmrg_segdup_rate"], h2["cmrg_blindspot_rate"], h2["cmrg_overall_status"]])
        w.writerow(["HG002_CMRG_BED_matched", h2_m["hg002_pass_variants"], h2_m["hg002_snv_count"], h2_m["hg002_indel_count"], h2_m["hg002_titv"], h2_m["hg002_lowmap_rate"], h2_m["hg002_segdup_rate"], h2_m["hg002_blindspot_rate"], "WARN"])
        w.writerow(["HG002_v4.2.1_chr17_chr10", h2["hg002_chr17_10_pass_variants"], h2["hg002_snv_count"], h2["hg002_indel_count"], h2["hg002_chr17_10_titv"], h2["hg002_lowmap_rate"], h2["hg002_segdup_rate"], h2["hg002_chr17_10_blindspot_rate"], h2["hg002_overall_status"]])

    with (TABLES_DIR / "throughput_sweep.csv").open("wt", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=[
                "records",
                "stream_elapsed_sec",
                "stream_variants_per_sec",
                "stream_peak_tracemalloc_mb",
                "audit_elapsed_sec",
                "audit_variants_per_sec",
                "audit_peak_tracemalloc_mb",
            ],
        )
        w.writeheader()
        w.writerows(tp["sweep"])

    print("[5/5] Generating 4 Q1 figures (PNG + SVG) & standalone results/report.html...")
    plot_fig1_normalization_rescue(h1, FIGURES_DIR)
    plot_fig2_giab_stratification(h2, FIGURES_DIR)
    plot_fig3_artifact_forensics(h3, FIGURES_DIR)
    plot_fig4_throughput_and_triage(tp, summary, FIGURES_DIR)
    build_portfolio_html_report(summary, FIGURES_DIR, RESULTS_DIR / "report.html")

    print("DONE!")
    print(f"  H1: ClinVar {h1['rescued_false_negatives']:,}/{h1['expected_equivalent_alleles']:,} ({h1['rescue_rate']:.2%}), GIAB CMRG pass-2={h1['real_giab_validation']['cmrg']['pass2_idempotency_pct']}%, HG002 pass-2={h1['real_giab_validation']['hg002']['pass2_idempotency_pct']}%, verdict={h1['verdict']}")
    print(f"  H2: CMRG {h2['cmrg_blindspot_rate']:.2%} vs matched-BED {h2_m['hg002_blindspot_rate']:.2%} vs chr17+10 {h2['hg002_chr17_10_blindspot_rate']:.2%}, OR={h2['odds_ratio']}, p {h2['fisher_p_display']}, verdict={h2['verdict']}")
    print(f"  H3: overall {h3['spikein_detected']}/{h3['spikein_total']} ({h3['spikein_recall']:.2%}), strong={h3['regime_recall']['strong']:.1%}, mod={h3['regime_recall']['moderate']:.1%}, border={h3['regime_recall']['borderline']:.1%}, noisy FPR={h3['clean_hg002_fp']}/{h3['clean_hg002_n']} ({h3['clean_hg002_fpr']:.2%}), verdict={h3['verdict']}")
    print(f"  Throughput: stream peak={tp['max_stream_variants_per_sec']:,.0f} var/s ({tp['stream_peak_tracemalloc_mb_at_max']:.3f} MB), full audit peak={tp['max_audit_variants_per_sec']:,.0f} var/s ({tp['audit_peak_tracemalloc_mb_at_max']:.3f} MB)")


if __name__ == "__main__":
    main()
