"""VCF concordance diff engine comparing naive vs. normalized matching."""

from __future__ import annotations

from pathlib import Path

from bio_variant_auditor.models import DiffSummary
from bio_variant_auditor.normalize import ReferenceFASTA, normalize_allele
from bio_variant_auditor.vcf_io import (
    canonicalize_contig,
    classify_contig_style,
    compute_sha256_and_size,
    stream_vcf,
)


def _collect_allele_sets(
    vcf_path: str | Path,
    ref_fasta: ReferenceFASTA | None = None,
    contig_filter: set[str] | None = None,
    max_records: int | None = None,
) -> tuple[int, set[str], set[str], set[str]]:
    _, records = stream_vcf(vcf_path, contig_filter=contig_filter, max_records=max_records)
    n_records = 0
    naive_keys: set[str] = set()
    norm_keys: set[str] = set()
    contigs: set[str] = set()

    for rec in records:
        n_records += 1
        contigs.add(rec.chrom)
        naive_keys.add(f"{rec.chrom}:{rec.pos}:{rec.ref}:{','.join(rec.alts)}")

        canon_c = canonicalize_contig(rec.chrom)
        for alt in rec.alts:
            na = normalize_allele(rec.chrom, rec.pos, rec.ref, alt, ref_fasta=ref_fasta)
            norm_keys.add(f"{canon_c}:{na.pos}:{na.ref}:{na.alt}")

    return n_records, naive_keys, norm_keys, contigs


def diff_vcfs(
    vcf_a: str | Path,
    vcf_b: str | Path,
    fasta_path: str | Path | None = None,
    contig_filter: set[str] | None = None,
    max_records: int | None = None,
    out_tsv: str | Path | None = None,
) -> DiffSummary:
    """Compare two VCFs under naive exact keys vs. canonical normalized biallelic keys."""
    sha_a, _ = compute_sha256_and_size(vcf_a)
    sha_b, _ = compute_sha256_and_size(vcf_b)
    ref_fasta = ReferenceFASTA.from_fasta(fasta_path) if fasta_path else None
    mode = "left_aligned_fasta" if ref_fasta is not None else "trimmed_only"

    rec_a, naive_a, norm_a, contigs_a = _collect_allele_sets(
        vcf_a, ref_fasta=ref_fasta, contig_filter=contig_filter, max_records=max_records
    )
    rec_b, naive_b, norm_b, contigs_b = _collect_allele_sets(
        vcf_b, ref_fasta=ref_fasta, contig_filter=contig_filter, max_records=max_records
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
    rescued = max(0, norm_shared - naive_shared)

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
        rescued_false_negatives=rescued,
        contig_drift_detected=drift,
        contig_style_a=style_a,
        contig_style_b=style_b,
        normalization_mode=mode,
    )
