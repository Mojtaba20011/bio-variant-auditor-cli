"""Tan, Abecasis & Kang (2015) allele normalization, multi-sample splitting, Number=G remapping & .fai FASTA."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import BinaryIO, Literal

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


@dataclass(slots=True)
class _FaiEntry:
    """Byte-offset index entry for a single FASTA contig (mirrors samtools faidx)."""

    length: int
    offset: int
    linebases: int
    linewidth: int


class ReferenceFASTA:
    """FASTA random-access lookup supporting .fai disk indexing and .fa.gz fallback.

    Uncompressed FASTA files use constant O(C) memory (contig offset table only)
    via an existing `<ref>.fai` index or a single-pass streaming byte-offset scan.
    Gzipped FASTA files (`.gz`) fall back transparently to an in-memory dictionary.
    """

    def __init__(
        self,
        *,
        access_mode: Literal["fai_indexed", "in_memory"],
        seqs: dict[str, str] | None = None,
        fai: dict[str, _FaiEntry] | None = None,
        fh: BinaryIO | None = None,
    ) -> None:
        self.access_mode: Literal["fai_indexed", "in_memory"] = access_mode
        self._seqs: dict[str, str] = seqs or {}
        self._fai: dict[str, _FaiEntry] = fai or {}
        self._fh: BinaryIO | None = fh

    def __enter__(self) -> ReferenceFASTA:
        return self

    def __exit__(self, *_: object) -> None:
        self.close()

    def close(self) -> None:
        if self._fh is not None:
            self._fh.close()
            self._fh = None

    @staticmethod
    def _is_gzip(path: Path) -> bool:
        with path.open("rb") as fh:
            return fh.read(2) == b"\x1f\x8b"

    @staticmethod
    def _parse_fai_file(fai_path: Path) -> dict[str, _FaiEntry]:
        entries: dict[str, _FaiEntry] = {}
        with fai_path.open("rt", encoding="utf-8") as fh:
            for raw in fh:
                line = raw.strip()
                if not line:
                    continue
                parts = line.split("\t")
                if len(parts) < 5:
                    continue
                name = parts[0].split()[0]
                entries[canonicalize_contig(name)] = _FaiEntry(
                    length=int(parts[1]),
                    offset=int(parts[2]),
                    linebases=int(parts[3]),
                    linewidth=int(parts[4]),
                )
        return entries

    @staticmethod
    def _scan_uncompressed_fai(path: Path) -> dict[str, _FaiEntry]:
        """Build a samtools-compatible byte-offset index without loading sequences into RAM."""
        entries: dict[str, _FaiEntry] = {}
        cur_name: str | None = None
        cur_offset = 0
        cur_len = 0
        cur_linebases = 0
        cur_linewidth = 0

        with path.open("rb") as fh:
            while True:
                line_start = fh.tell()
                raw = fh.readline()
                if not raw:
                    break
                if raw.startswith(b">"):
                    if cur_name is not None:
                        entries[canonicalize_contig(cur_name)] = _FaiEntry(
                            length=cur_len,
                            offset=cur_offset,
                            linebases=cur_linebases or cur_len,
                            linewidth=cur_linewidth or cur_len,
                        )
                    cur_name = raw[1:].decode("utf-8", errors="replace").strip().split()[0]
                    cur_offset = fh.tell()
                    cur_len = 0
                    cur_linebases = 0
                    cur_linewidth = 0
                else:
                    stripped = raw.rstrip(b"\r\n")
                    if not stripped:
                        continue
                    if cur_linebases == 0:
                        cur_offset = line_start
                        cur_linebases = len(stripped)
                        cur_linewidth = len(raw)
                    cur_len += len(stripped)

        if cur_name is not None:
            entries[canonicalize_contig(cur_name)] = _FaiEntry(
                length=cur_len,
                offset=cur_offset,
                linebases=cur_linebases or cur_len,
                linewidth=cur_linewidth or cur_len,
            )
        return entries

    @classmethod
    def from_fasta(cls, path: str | Path) -> ReferenceFASTA:
        p = Path(path)
        if cls._is_gzip(p):
            seqs: dict[str, str] = {}
            cur_name: str | None = None
            buf: list[str] = []
            with open_text_auto(p) as fh:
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
            return cls(access_mode="in_memory", seqs=seqs)

        fai_path = Path(f"{p}.fai")
        entries = cls._parse_fai_file(fai_path) if fai_path.exists() else cls._scan_uncompressed_fai(p)
        fh_bin = p.open("rb")
        return cls(access_mode="fai_indexed", fai=entries, fh=fh_bin)

    def sequence_slice_1based(self, chrom: str, pos_1based: int, length: int) -> str | None:
        """Return uppercase reference sequence for 1-based [pos_1based, pos_1based + length - 1]."""
        if length <= 0 or pos_1based < 1:
            return None
        canon = canonicalize_contig(chrom)
        if self.access_mode == "in_memory":
            seq = self._seqs.get(canon)
            if seq is None or pos_1based + length - 1 > len(seq):
                return None
            return seq[pos_1based - 1 : pos_1based - 1 + length]

        entry = self._fai.get(canon)
        if entry is None or self._fh is None or pos_1based + length - 1 > entry.length:
            return None
        start0 = pos_1based - 1
        end0 = start0 + length
        out: list[bytes] = []
        pos0 = start0
        while pos0 < end0:
            line_idx = pos0 // entry.linebases
            line_col = pos0 % entry.linebases
            take = min(end0 - pos0, entry.linebases - line_col)
            byte_pos = entry.offset + line_idx * entry.linewidth + line_col
            self._fh.seek(byte_pos)
            chunk = self._fh.read(take)
            if len(chunk) < take:
                return None
            out.append(chunk)
            pos0 += take
        return b"".join(out).decode("ascii", errors="replace").upper()

    def base_at_1based(self, chrom: str, pos_1based: int) -> str | None:
        return self.sequence_slice_1based(chrom, pos_1based, 1)


def verify_ref_matches_fasta(
    chrom: str,
    pos_1based: int,
    ref: str,
    ref_fasta: ReferenceFASTA,
) -> tuple[bool, str | None]:
    """Check whether VCF REF matches the supplied FASTA at (chrom, pos_1based)."""
    exp = ref_fasta.sequence_slice_1based(chrom, pos_1based, len(ref))
    if exp is None:
        return False, None
    return exp == ref.upper(), exp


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


@dataclass(slots=True)
class RemapCounters:
    """Tracks Number=G remaps and unremappable fields cleared during splitting."""

    number_g_remapped: int = 0
    unremappable_cleared: int = 0
    warning_keys: set[str] = field(default_factory=set)


def _remap_number_g(
    val: str,
    n_alleles: int,
    alt_idx: int,
) -> tuple[str, bool, bool]:
    """Remap a VCF Number=G field (PL/GL/GP) for split biallelic record (0, k).

    Returns (new_value, was_remapped, was_cleared_unremappable).
    Follows VCFv4.2/4.3 genotype ordering: F(a, b) = b * (b + 1) // 2 + a for a <= b.
    """
    if val == ".":
        return ".", False, False
    parts = val.split(",")
    k = alt_idx + 1
    diploid_len = n_alleles * (n_alleles + 1) // 2
    if len(parts) == diploid_len:
        idx_0k = k * (k + 1) // 2
        idx_kk = idx_0k + k
        return f"{parts[0]},{parts[idx_0k]},{parts[idx_kk]}", True, False
    if len(parts) == n_alleles:
        # Haploid Number=G
        return f"{parts[0]},{parts[k]}", True, False
    return ".", False, True


def _remap_number_field(
    val: str,
    number: str | None,
    n_alleles: int,
    alt_idx: int,
    field_name: str = "",
    counters: RemapCounters | None = None,
) -> str:
    """Select the appropriate entry for a split ALT allele (0-based alt_idx)."""
    if number not in {"A", "R", "G"} or val == ".":
        return val
    parts = val.split(",")
    if number == "A":
        if len(parts) == n_alleles - 1 and alt_idx < len(parts):
            return parts[alt_idx]
        if counters is not None:
            counters.unremappable_cleared += 1
            counters.warning_keys.add(f"Number=A cardinality mismatch on field '{field_name}'")
        return "."
    if number == "R":
        if len(parts) == n_alleles and len(parts) >= alt_idx + 2:
            return f"{parts[0]},{parts[alt_idx + 1]}"
        if counters is not None:
            counters.unremappable_cleared += 1
            counters.warning_keys.add(f"Number=R cardinality mismatch on field '{field_name}'")
        return "."
    # Number=G (PL, GL, GP)
    new_val, remapped, cleared = _remap_number_g(val, n_alleles=n_alleles, alt_idx=alt_idx)
    if counters is not None:
        if remapped:
            counters.number_g_remapped += 1
        elif cleared:
            counters.unremappable_cleared += 1
            counters.warning_keys.add(
                f"Number=G unsupported ploidy/cardinality cleared to '.' on field '{field_name}'"
            )
    return new_val


def _remap_info(
    info_raw: str,
    header: VCFHeader,
    n_alleles: int,
    alt_idx: int,
    counters: RemapCounters | None = None,
) -> str:
    if not info_raw or info_raw == ".":
        return info_raw
    out: list[str] = []
    for token in info_raw.split(";"):
        if "=" not in token:
            out.append(token)
            continue
        k, v = token.split("=", 1)
        remapped = _remap_number_field(
            v,
            header.info_number.get(k),
            n_alleles=n_alleles,
            alt_idx=alt_idx,
            field_name=f"INFO/{k}",
            counters=counters,
        )
        out.append(f"{k}={remapped}")
    return ";".join(out)


def _remap_single_sample(
    keys: list[str],
    sample_raw: str,
    header: VCFHeader,
    n_alleles: int,
    alt_idx: int,
    counters: RemapCounters | None = None,
) -> str:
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
            new_vals.append(
                _remap_number_field(
                    v,
                    header.format_number.get(k),
                    n_alleles=n_alleles,
                    alt_idx=alt_idx,
                    field_name=f"FORMAT/{k}",
                    counters=counters,
                )
            )
    return ":".join(new_vals)


def _remap_samples(
    fmt_raw: str | None,
    samples_raw: list[str],
    header: VCFHeader,
    n_alleles: int,
    alt_idx: int,
    counters: RemapCounters | None = None,
) -> tuple[str | None, list[str]]:
    if not fmt_raw or not samples_raw:
        return fmt_raw, samples_raw
    keys = fmt_raw.split(":")
    remapped = [
        _remap_single_sample(keys, s, header, n_alleles=n_alleles, alt_idx=alt_idx, counters=counters)
        for s in samples_raw
    ]
    return fmt_raw, remapped


def split_and_normalize_record(
    rec: VCFRecord,
    header: VCFHeader,
    split_multiallelic: bool = True,
    ref_fasta: ReferenceFASTA | None = None,
    counters: RemapCounters | None = None,
) -> list[tuple[str, NormalizedAllele, str, str | None, list[str]]]:
    """Return normalized allele tuples for a VCFRecord across ALL sample columns."""
    results: list[tuple[str, NormalizedAllele, str, str | None, list[str]]] = []
    n_alleles = 1 + len(rec.alts)
    if len(rec.alts) > 1 and split_multiallelic:
        for idx, alt in enumerate(rec.alts):
            norm = normalize_allele(rec.chrom, rec.pos, rec.ref, alt, ref_fasta=ref_fasta)
            new_info = _remap_info(rec.info_raw, header, n_alleles=n_alleles, alt_idx=idx, counters=counters)
            new_fmt, new_samples = _remap_samples(
                rec.fmt_raw,
                rec.samples_raw,
                header,
                n_alleles=n_alleles,
                alt_idx=idx,
                counters=counters,
            )
            results.append((alt, norm, new_info, new_fmt, new_samples))
    else:
        alt = rec.alts[0] if rec.alts else "."
        norm = normalize_allele(rec.chrom, rec.pos, rec.ref, alt, ref_fasta=ref_fasta)
        results.append((",".join(rec.alts), norm, rec.info_raw, rec.fmt_raw, rec.samples_raw))
    return results


def normalize_vcf_file(
    input_path: str | Path,
    output_path: str | Path,
    fasta_path: str | Path | None = None,
    split_multiallelic: bool = True,
    ref_mismatch_policy: Literal["error", "skip", "warn"] = "error",
) -> NormalizationStats:
    """Stream-normalize a VCF/VCF.GZ file (single- or multi-sample) and write a clean VCF."""
    in_p = Path(input_path)
    out_p = Path(output_path)
    out_p.parent.mkdir(parents=True, exist_ok=True)

    sha_in, _ = compute_sha256_and_size(in_p)
    ref_fasta = ReferenceFASTA.from_fasta(fasta_path) if fasta_path else None
    mode: Literal["trimmed_only", "left_aligned_fasta"] = (
        "left_aligned_fasta" if ref_fasta is not None else "trimmed_only"
    )
    fasta_access: Literal["none", "fai_indexed", "in_memory"] = (
        ref_fasta.access_mode if ref_fasta is not None else "none"
    )

    header, records = stream_vcf(in_p)
    in_records = 0
    out_records = 0
    split_sites = 0
    right_trimmed = 0
    left_trimmed = 0
    left_aligned = 0
    unchanged = 0
    ref_mismatches = 0
    counters = RemapCounters()
    warnings: list[str] = []

    try:
        with out_p.open("wt", encoding="utf-8", newline="\n") as out_fh:
            for hline in header.raw_lines:
                out_fh.write(hline + "\n")
            out_fh.write(
                f"##bio_variant_auditor_normalize=mode={mode};"
                f"split_multiallelic={split_multiallelic};"
                f"fasta_access={fasta_access};"
                f"ref_mismatch_policy={ref_mismatch_policy}\n"
            )
            if header.chrom_line:
                out_fh.write(header.chrom_line + "\n")
            else:
                out_fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

            expected_samples = len(header.samples)
            for rec in records:
                in_records += 1
                if expected_samples > 0 and len(rec.samples_raw) != expected_samples:
                    raise ValueError(
                        f"Sample column count mismatch at {rec.chrom}:{rec.pos}: "
                        f"expected {expected_samples} sample(s) from #CHROM header, "
                        f"found {len(rec.samples_raw)}."
                    )

                rec_fasta = ref_fasta
                if ref_fasta is not None:
                    matched, exp_ref = verify_ref_matches_fasta(rec.chrom, rec.pos, rec.ref, ref_fasta)
                    if not matched:
                        ref_mismatches += 1
                        exp_disp = exp_ref if exp_ref is not None else "<missing/out-of-bounds>"
                        msg = (
                            f"REF mismatch at {rec.chrom}:{rec.pos}: "
                            f"VCF REF='{rec.ref}' != FASTA='{exp_disp}'"
                        )
                        if ref_mismatch_policy == "error":
                            raise ValueError(msg)
                        if ref_mismatch_policy == "skip":
                            if len(warnings) < 20:
                                warnings.append(f"Skipped: {msg}")
                            continue
                        # policy == "warn": fall back to trimmed_only for this record
                        rec_fasta = None
                        if len(warnings) < 20:
                            warnings.append(f"Fallback to trimmed_only: {msg}")

                if len(rec.alts) > 1 and split_multiallelic:
                    split_sites += 1
                expanded = split_and_normalize_record(
                    rec,
                    header,
                    split_multiallelic=split_multiallelic,
                    ref_fasta=rec_fasta,
                    counters=counters,
                )
                qual_str = "." if rec.qual is None else f"{rec.qual:g}"
                for alt_out, norm, new_info, new_fmt, new_samples in expanded:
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
                    if new_fmt is not None and new_samples:
                        cols.extend([new_fmt, *new_samples])
                    out_fh.write("\t".join(cols) + "\n")
    finally:
        if ref_fasta is not None:
            ref_fasta.close()

    for wkey in sorted(counters.warning_keys):
        warnings.append(wkey)

    sha_out, _ = compute_sha256_and_size(out_p)
    return NormalizationStats(
        input_path=str(in_p),
        output_path=str(out_p),
        normalization_mode=mode,
        fasta_access_mode=fasta_access,
        ref_mismatch_policy=ref_mismatch_policy,
        ref_mismatch_records=ref_mismatches,
        split_multiallelic=split_multiallelic,
        samples_processed=len(header.samples),
        input_records=in_records,
        output_records=out_records,
        multiallelic_sites_split=split_sites,
        alleles_right_trimmed=right_trimmed,
        alleles_left_trimmed=left_trimmed,
        alleles_left_aligned_fasta=left_aligned,
        alleles_unchanged=unchanged,
        number_g_fields_remapped=counters.number_g_remapped,
        unremappable_fields_cleared=counters.unremappable_cleared,
        warnings=warnings,
        sha256_input=sha_in,
        sha256_output=sha_out,
    )
