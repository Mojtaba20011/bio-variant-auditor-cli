"""VCF concordance diff engine comparing naive vs. canonical normalized matching (O(N) RAM)."""

from __future__ import annotations

from pathlib import Path
from typing import Literal

from bio_variant_auditor.models import DiffSummary
from bio_variant_auditor.normalize import (
    ReferenceFASTA,
    normalize_allele,
    verify_ref_matches_fasta,
)
from bio_variant_auditor.vcf_io import (
    canonicalize_contig,
    classify_contig_style,
    compute_sha256_and_size,
    stream_vcf,
)


def _collect_allele_sets(
    vcf_path: str | Path,
    ref_fasta: ReferenceFASTA | None = None,
    ref_mismatch_policy: Literal["error", "skip", "warn"] = "error",
    contig_filter: set[str] | None = None,
    max_records: int | None = None,
) -> tuple[int, set[str], set[str], set[str], str]:
    header, records = stream_vcf(vcf_path, contig_filter=contig_filter, max_records=max_records)
    n_records = 0
    naive_keys: set[str] = set()
    norm_keys: set[str] = set()
    contigs: set[str] = set()

    for rec in records:
        rec_fasta = ref_fasta
        if ref_fasta is not None:
            matched, exp_ref = verify_ref_matches_fasta(rec.chrom, rec.pos, rec.ref, ref_fasta)
            if not matched:
                exp_disp = exp_ref if exp_ref is not None else "<missing/out-of-bounds>"
                msg = (
                    f"REF mismatch in {vcf_path} at {rec.chrom}:{rec.pos}: "
                    f"VCF REF='{rec.ref}' != FASTA='{exp_disp}'"
                )
                if ref_mismatch_policy == "error":
                    raise ValueError(msg)
                if ref_mismatch_policy == "skip":
                    continue
                rec_fasta = None

        n_records += 1
        contigs.add(rec.chrom)
        naive_keys.add(f"{rec.chrom}:{rec.pos}:{rec.ref}:{','.join(rec.alts)}")

        canon_c = canonicalize_contig(rec.chrom)
        for alt in rec.alts:
            na = normalize_allele(rec.chrom, rec.pos, rec.ref, alt, ref_fasta=rec_fasta)
            norm_keys.add(f"{canon_c}:{na.pos}:{na.ref}:{na.alt}")

    return n_records, naive_keys, norm_keys, contigs, header.detected_genome_build


def diff_vcfs(
    vcf_a: str | Path,
    vcf_b: str | Path,
    fasta_path: str | Path | None = None,
    contig_filter: set[str] | None = None,
    max_records: int | None = None,
    out_tsv: str | Path | None = None,
    allow_build_mismatch: bool = False,
    ref_mismatch_policy: Literal["error", "skip", "warn"] = "error",
) -> DiffSummary:
    """Compare two VCFs under naive exact keys vs. canonical normalized biallelic keys.

    Note: Holds biallelic allele key sets in memory (O(N) RAM in unique allele count).
    Contig canonicalization does NOT liftover coordinates across genome builds.
    """
    sha_a, _ = compute_sha256_and_size(vcf_a)
    sha_b, _ = compute_sha256_and_size(vcf_b)
    ref_fasta = ReferenceFASTA.from_fasta(fasta_path) if fasta_path else None
    mode: Literal["trimmed_only", "left_aligned_fasta"] = (
        "left_aligned_fasta" if ref_fasta is not None else "trimmed_only"
    )

    try:
        rec_a, naive_a, norm_a, contigs_a, build_a = _collect_allele_sets(
            vcf_a,
            ref_fasta=ref_fasta,
            ref_mismatch_policy=ref_mismatch_policy,
            contig_filter=contig_filter,
            max_records=max_records,
        )
        rec_b, naive_b, norm_b, contigs_b, build_b = _collect_allele_sets(
            vcf_b,
            ref_fasta=ref_fasta,
            ref_mismatch_policy=ref_mismatch_policy,
            contig_filter=contig_filter,
            max_records=max_records,
        )
    finally:
        if ref_fasta is not None:
            ref_fasta.close()

    build_mismatch = build_a != "unknown" and build_b != "unknown" and build_a != build_b
    build_warning: str | None = None
    if build_mismatch:
        msg = (
            f"Genome build mismatch detected: '{vcf_a}' is {build_a} while '{vcf_b}' is {build_b}. "
            "Contig canonicalization cannot liftover coordinates between genome builds."
        )
        if not allow_build_mismatch:
            raise ValueError(msg)
        build_warning = f"Proceeding with --allow-build-mismatch: {msg}"
    elif build_a == "unknown" or build_b == "unknown":
        build_warning = (
            f"Genome build could not be verified for at least one input "
            f"(A={build_a}, B={build_b}). Contig canonicalization assumes both VCFs share the same build."
        )

    naive_shared = len(naive_a & naive_b)
    naive_only_a = len(naive_a - naive_b)
    naive_only_b = len(naive_b - naive_a)
    naive_union = len(naive_a | naive_b)
    naive_jaccard = round(naive_shared / naive_union, 6) if naive_union > 0 else 1.0

    norm_shared = len(norm_a & norm_b)
    norm_only_a = len(norm_a - norm_b)
    norm_only_b = len(norm_b - norm_a)
    norm_union = len(norm_a | norm_b)
    norm_jaccard = round(norm_shared / norm_union, 6) if norm_union > 0 else 1.0

    style_a = classify_contig_style(contigs_a)
    style_b = classify_contig_style(contigs_b)
    drift = style_a != style_b and "empty" not in {style_a, style_b}
    recovered = max(0, norm_shared - naive_shared)

    if out_tsv is not None:
        out_p = Path(out_tsv)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        with out_p.open("wt", encoding="utf-8", newline="\n") as fh:
            fh.write("status\tcanonical_key\n")
            for key in sorted(norm_a - norm_b):
                fh.write(f"ONLY_A\t{key}\n")
            for key in sorted(norm_b - norm_a):
                fh.write(f"ONLY_B\t{key}\n")

    return DiffSummary(
        vcf_a=str(vcf_a),
        vcf_b=str(vcf_b),
        sha256_a=sha_a,
        sha256_b=sha_b,
        records_a=rec_a,
        records_b=rec_b,
        biallelic_alleles_a=len(norm_a),
        biallelic_alleles_b=len(norm_b),
        naive_shared=naive_shared,
        naive_only_a=naive_only_a,
        naive_only_b=naive_only_b,
        naive_jaccard=naive_jaccard,
        normalized_shared=norm_shared,
        normalized_only_a=norm_only_a,
        normalized_only_b=norm_only_b,
        normalized_jaccard=norm_jaccard,
        rescued_false_negatives=recovered,
        representation_mismatches_recovered=recovered,
        contig_drift_detected=drift,
        contig_style_a=style_a,
        contig_style_b=style_b,
        genome_build_a=build_a,
        genome_build_b=build_b,
        genome_build_mismatch=build_mismatch,
        genome_build_warning=build_warning,
        normalization_mode=mode,
    )
