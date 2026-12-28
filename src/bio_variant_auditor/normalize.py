"""Tan, Abecasis & Kang (2015) parsimonious allele normalization & multi-allelic splitting."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from bio_variant_auditor.models import NormalizationStats
from bio_variant_auditor.vcf_io import (
    VCFHeader,
    VCFRecord,
    canonicalize_contig,
    compute_sha256_and_size,
    open_text_auto,
    stream_vcf,
)


@dataclass(slots=True)
class NormalizedAllele:
    """Result of normalizing a single (pos, ref, alt) allele."""

    pos: int
    ref: str
    alt: str
    right_trimmed: bool = False
    left_trimmed: bool = False
    left_aligned_fasta: bool = False


class ReferenceFASTA:
    """Lightweight in-memory FASTA lookup keyed by canonical contig for left-alignment."""

    def __init__(self, seqs: dict[str, str]) -> None:
        self._seqs = seqs

    @classmethod
    def from_fasta(cls, path: str | Path) -> ReferenceFASTA:
        seqs: dict[str, str] = {}
        cur_name: str | None = None
        buf: list[str] = []
        with open_text_auto(path) as fh:
            for raw in fh:
                line = raw.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if cur_name is not None:
                        seqs[canonicalize_contig(cur_name)] = "".join(buf).upper()
                    cur_name = line[1:].split()[0]
                    buf = []
                else:
                    buf.append(line)
            if cur_name is not None:
                seqs[canonicalize_contig(cur_name)] = "".join(buf).upper()
        return cls(seqs)

    def base_at_1based(self, chrom: str, pos_1based: int) -> str | None:
        seq = self._seqs.get(canonicalize_contig(chrom))
        if seq is None or pos_1based < 1 or pos_1based > len(seq):
            return None
        return seq[pos_1based - 1]


def normalize_allele(
    chrom: str,
    pos: int,
    ref: str,
    alt: str,
    ref_fasta: ReferenceFASTA | None = None,
) -> NormalizedAllele:
    """Normalize a single REF/ALT pair using Tan et al. (2015) rules.

    Without `ref_fasta`, performs exact right-trimming and left-trimming (`trimmed_only`).
    With `ref_fasta`, additionally performs full parsimonious left-alignment across repeats.
    """
    if alt.startswith("<") or alt in {"*", "."}:
        return NormalizedAllele(pos=pos, ref=ref, alt=alt)

    r = ref.upper()
    a = alt.upper()
    p = pos
    right_trimmed = False
    left_trimmed = False
    left_aligned = False

    if ref_fasta is not None:
        # Full Tan et al. (2015) Algorithm 1 loop
        while True:
            changed = False
            if r[-1] == a[-1]:
                if (len(r) == 1 or len(a) == 1) and p > 1:
                    prev_base = ref_fasta.base_at_1based(chrom, p - 1)
                    if prev_base is not None:
                        r = prev_base + r
                        a = prev_base + a
                        p -= 1
                        left_aligned = True
                        changed = True
                if len(r) > 1 and len(a) > 1 and r[-1] == a[-1]:
                    r = r[:-1]
                    a = a[:-1]
                    right_trimmed = True
                    changed = True
            if not changed:
                break
        while len(r) > 1 and len(a) > 1 and r[0] == a[0]:
            r = r[1:]
            a = a[1:]
            p += 1
            left_trimmed = True
    else:
        # Pure parsimonious trimming (trimmed_only mode; no FASTA prepend)
        while len(r) > 1 and len(a) > 1 and r[-1] == a[-1]:
            r = r[:-1]
            a = a[:-1]
            right_trimmed = True
        while len(r) > 1 and len(a) > 1 and r[0] == a[0]:
            r = r[1:]
            a = a[1:]
            p += 1
            left_trimmed = True

    return NormalizedAllele(
        pos=p,
        ref=r,
        alt=a,
        right_trimmed=right_trimmed,
        left_trimmed=left_trimmed,
        left_aligned_fasta=left_aligned,
    )


def _remap_number_field(val: str, number: str | None, alt_idx: int) -> str:
    """Select the appropriate entry for a split ALT allele (0-based alt_idx)."""
    if number not in {"A", "R"} or val == ".":
        return val
    parts = val.split(",")
    if number == "A":
        return parts[alt_idx] if alt_idx < len(parts) else "."
    # Number=R has REF at index 0 and ALT_i at index alt_idx + 1
    if len(parts) >= alt_idx + 2:
        return f"{parts[0]},{parts[alt_idx + 1]}"
    return val


def _remap_info(info_raw: str, header: VCFHeader, alt_idx: int) -> str:
    if not info_raw or info_raw == ".":
        return info_raw
    out: list[str] = []
    for token in info_raw.split(";"):
        if "=" not in token:
            out.append(token)
            continue
        k, v = token.split("=", 1)
        out.append(f"{k}={_remap_number_field(v, header.info_number.get(k), alt_idx)}")
    return ";".join(out)


def _remap_sample(
    fmt_raw: str | None,
    sample_raw: str | None,
    header: VCFHeader,
    alt_idx: int,
) -> tuple[str | None, str | None]:
    if not fmt_raw or not sample_raw:
        return fmt_raw, sample_raw
    keys = fmt_raw.split(":")
    vals = sample_raw.split(":")
    new_vals: list[str] = []
    target_gt = str(alt_idx + 1)
    for k, v in zip(keys, vals, strict=False):
        if k == "GT" and v not in {".", "./.", ".|."}:
            sep = "|" if "|" in v else "/"
            alleles = v.split(sep)
            mapped = ["1" if a == target_gt else ("0" if a == "0" else ".") for a in alleles]
            new_vals.append(sep.join(mapped))
        else:
            new_vals.append(_remap_number_field(v, header.format_number.get(k), alt_idx))
    return fmt_raw, ":".join(new_vals)


def split_and_normalize_record(
    rec: VCFRecord,
    header: VCFHeader,
    split_multiallelic: bool = True,
    ref_fasta: ReferenceFASTA | None = None,
) -> list[tuple[str, NormalizedAllele, str, str | None, str | None]]:
    """Return normalized allele tuples for a VCFRecord."""
    results: list[tuple[str, NormalizedAllele, str, str | None, str | None]] = []
    if len(rec.alts) > 1 and split_multiallelic:
        for idx, alt in enumerate(rec.alts):
            norm = normalize_allele(rec.chrom, rec.pos, rec.ref, alt, ref_fasta=ref_fasta)
            new_info = _remap_info(rec.info_raw, header, idx)
            new_fmt, new_sample = _remap_sample(rec.fmt_raw, rec.sample_raw, header, idx)
            results.append((alt, norm, new_info, new_fmt, new_sample))
    else:
        alt = rec.alts[0] if rec.alts else "."
        norm = normalize_allele(rec.chrom, rec.pos, rec.ref, alt, ref_fasta=ref_fasta)
        results.append((",".join(rec.alts), norm, rec.info_raw, rec.fmt_raw, rec.sample_raw))
    return results


def normalize_vcf_file(
    input_path: str | Path,
    output_path: str | Path,
    fasta_path: str | Path | None = None,
    split_multiallelic: bool = True,
) -> NormalizationStats:
    """Stream-normalize a VCF/VCF.GZ file and write a clean normalized VCF."""
    in_p = Path(input_path)
    out_p = Path(output_path)
    out_p.parent.mkdir(parents=True, exist_ok=True)

    sha_in, _ = compute_sha256_and_size(in_p)
    ref_fasta = ReferenceFASTA.from_fasta(fasta_path) if fasta_path else None
    mode = "left_aligned_fasta" if ref_fasta is not None else "trimmed_only"

    header, records = stream_vcf(in_p)
    in_records = 0
    out_records = 0
    split_sites = 0
    right_trimmed = 0
    left_trimmed = 0
    left_aligned = 0
    unchanged = 0

    with out_p.open("wt", encoding="utf-8", newline="\n") as out_fh:
        for hline in header.raw_lines:
            out_fh.write(hline + "\n")
        out_fh.write(f"##bio_variant_auditor_normalize=mode={mode};split_multiallelic={split_multiallelic}\n")
        if header.chrom_line:
            out_fh.write(header.chrom_line + "\n")
        else:
            out_fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

        for rec in records:
            in_records += 1
            if len(rec.alts) > 1 and split_multiallelic:
                split_sites += 1
            expanded = split_and_normalize_record(
                rec,
                header,
                split_multiallelic=split_multiallelic,
                ref_fasta=ref_fasta,
            )
            qual_str = "." if rec.qual is None else f"{rec.qual:g}"
            for alt_out, norm, new_info, new_fmt, new_sample in expanded:
                out_records += 1
                if norm.right_trimmed:
                    right_trimmed += 1
                if norm.left_trimmed:
                    left_trimmed += 1
                if norm.left_aligned_fasta:
                    left_aligned += 1
                if not (norm.right_trimmed or norm.left_trimmed or norm.left_aligned_fasta):
                    unchanged += 1

                final_alt = norm.alt if (len(rec.alts) == 1 or split_multiallelic) else alt_out
                cols = [
                    rec.chrom,
                    str(norm.pos),
                    rec.vid,
                    norm.ref,
                    final_alt,
                    qual_str,
                    rec.filt,
                    new_info,
                ]
                if new_fmt is not None and new_sample is not None:
                    cols.extend([new_fmt, new_sample])
                out_fh.write("\t".join(cols) + "\n")

    sha_out, _ = compute_sha256_and_size(out_p)
    return NormalizationStats(
        input_path=str(in_p),
        output_path=str(out_p),
        normalization_mode=mode,
        split_multiallelic=split_multiallelic,
        input_records=in_records,
        output_records=out_records,
        multiallelic_sites_split=split_sites,
        alleles_right_trimmed=right_trimmed,
        alleles_left_trimmed=left_trimmed,
        alleles_left_aligned_fasta=left_aligned,
        alleles_unchanged=unchanged,
        sha256_input=sha_in,
        sha256_output=sha_out,
    )
