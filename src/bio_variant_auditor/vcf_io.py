"""Constant-memory O(1)-RAM streaming VCF/VCF.GZ reader and spec validator."""

from __future__ import annotations

import gzip
import hashlib
import re
from collections.abc import Iterator
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal, TextIO

from bio_variant_auditor.models import GateStatus, VCFValidationReport

SUPPORTED_VCF_VERSIONS = frozenset({"VCFv4.1", "VCFv4.2", "VCFv4.3"})
_FILEFORMAT_RE = re.compile(r"^##fileformat=(VCFv\d+\.\d+)\s*$")
_CANONICAL_BASES = frozenset("ACGTN*")


@dataclass(slots=True)
class VCFHeader:
    """Parsed VCF header metadata."""

    fileformat: str | None = None
    raw_lines: list[str] = field(default_factory=list)
    samples: list[str] = field(default_factory=list)
    info_number: dict[str, str] = field(default_factory=dict)
    format_number: dict[str, str] = field(default_factory=dict)
    chrom_line: str | None = None


@dataclass(slots=True)
class VCFRecord:
    """Lightweight representation of a single VCF data row."""

    chrom: str
    pos: int
    vid: str
    ref: str
    alts: list[str]
    qual: float | None
    filt: str
    info_raw: str
    fmt_raw: str | None
    sample_raw: str | None
    raw_line: str

    def parse_info(self) -> dict[str, str]:
        """Parse INFO column lazily into a string mapping."""
        if not self.info_raw or self.info_raw == ".":
            return {}
        out: dict[str, str] = {}
        for token in self.info_raw.split(";"):
            if not token:
                continue
            if "=" in token:
                k, v = token.split("=", 1)
                out[k] = v
            else:
                out[token] = "true"
        return out

    def parse_format_sample(self) -> dict[str, str]:
        """Parse FORMAT and first sample column lazily."""
        if not self.fmt_raw or not self.sample_raw:
            return {}
        keys = self.fmt_raw.split(":")
        vals = self.sample_raw.split(":")
        return dict(zip(keys, vals, strict=False))


def open_text_auto(path: str | Path) -> TextIO:
    """Open plain-text or gzip-compressed VCF/BED/FASTA files cleanly."""
    p = Path(path)
    with p.open("rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(p, mode="rt", encoding="utf-8", errors="replace")
    return p.open(mode="rt", encoding="utf-8", errors="replace")


def compute_sha256_and_size(path: str | Path, chunk_size: int = 1024 * 1024) -> tuple[str, int]:
    """Compute SHA-256 hex digest and exact file byte length in streaming mode."""
    h = hashlib.sha256()
    total = 0
    with Path(path).open("rb") as fh:
        while chunk := fh.read(chunk_size):
            h.update(chunk)
            total += len(chunk)
    return h.hexdigest(), total


def _parse_header_number(line: str) -> tuple[str, str] | None:
    if "<" not in line or ">" not in line:
        return None
    inner = line[line.index("<") + 1 : line.rindex(">")]
    m_id = re.search(r"(?:^|,)ID=([^,]+)", inner)
    m_num = re.search(r"(?:^|,)Number=([^,]+)", inner)
    if m_id and m_num:
        return m_id.group(1), m_num.group(1)
    return None


def classify_contig_style(contigs: set[str]) -> Literal["chr_prefixed", "bare", "mixed", "empty"]:
    """Classify chromosome naming convention for drift detection."""
    if not contigs:
        return "empty"
    has_chr = any(c.startswith("chr") for c in contigs)
    has_bare = any(not c.startswith("chr") for c in contigs)
    if has_chr and has_bare:
        return "mixed"
    return "chr_prefixed" if has_chr else "bare"


def canonicalize_contig(chrom: str) -> str:
    """Normalize contig names for cross-build comparison (chr17 -> 17, chrM/MT -> MT)."""
    c = chrom.strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    if c.upper() == "M":
        return "MT"
    return c.upper() if c.upper() in {"X", "Y", "MT"} else c


def is_unnormalized_allele(ref: str, alt: str) -> bool:
    """Return True if a REF/ALT pair has avoidable leading or trailing padding."""
    if alt.startswith("<") or alt == "*" or alt == ".":
        return False
    r = ref.upper()
    a = alt.upper()
    return bool(len(r) > 1 and len(a) > 1 and (r[-1] == a[-1] or r[0] == a[0]))


def stream_vcf(
    path: str | Path,
    contig_filter: set[str] | None = None,
    max_records: int | None = None,
) -> tuple[VCFHeader, Iterator[VCFRecord]]:
    """Open a VCF/VCF.GZ file, parse header eagerly, and return a streaming iterator.

    Note: Caller should consume the iterator promptly or use `iter_vcf_records`.
    """
    fh = open_text_auto(path)
    header = VCFHeader()
    first_data_line: str | None = None

    for raw in fh:
        line = raw.rstrip("\r\n")
        if not line:
            continue
        if line.startswith("##"):
            header.raw_lines.append(line)
            if m := _FILEFORMAT_RE.match(line):
                header.fileformat = m.group(1)
            elif line.startswith("##INFO="):
                if pair := _parse_header_number(line):
                    header.info_number[pair[0]] = pair[1]
            elif line.startswith("##FORMAT=") and (pair := _parse_header_number(line)):
                header.format_number[pair[0]] = pair[1]
        elif line.startswith("#CHROM"):
            header.chrom_line = line
            cols = line.split("\t")
            if len(cols) > 9:
                header.samples = cols[9:]
        else:
            first_data_line = line
            break

    canon_filter = {canonicalize_contig(c) for c in contig_filter} if contig_filter else None

    def _gen() -> Iterator[VCFRecord]:
        emitted = 0
        try:
            if first_data_line is not None:
                rec = parse_vcf_line(first_data_line)
                if rec is not None and (
                    canon_filter is None or canonicalize_contig(rec.chrom) in canon_filter
                ):
                    yield rec
                    emitted += 1
                    if max_records is not None and emitted >= max_records:
                        return
            for raw in fh:
                line = raw.rstrip("\r\n")
                if not line or line.startswith("#"):
                    continue
                rec = parse_vcf_line(line)
                if rec is None:
                    continue
                if canon_filter is not None and canonicalize_contig(rec.chrom) not in canon_filter:
                    continue
                yield rec
                emitted += 1
                if max_records is not None and emitted >= max_records:
                    return
        finally:
            fh.close()

    return header, _gen()


def parse_vcf_line(line: str) -> VCFRecord | None:
    """Parse a single non-header VCF line into a VCFRecord or None if malformed."""
    cols = line.split("\t")
    if len(cols) < 8:
        return None
    try:
        pos = int(cols[1])
    except ValueError:
        return None
    if pos < 1:
        return None
    qual: float | None = None
    if cols[5] != ".":
        try:
            qual = float(cols[5])
        except ValueError:
            qual = None
    alts = cols[4].split(",") if cols[4] and cols[4] != "." else []
    fmt_raw = cols[8] if len(cols) > 8 else None
    sample_raw = cols[9] if len(cols) > 9 else None
    return VCFRecord(
        chrom=cols[0],
        pos=pos,
        vid=cols[2],
        ref=cols[3],
        alts=alts,
        qual=qual,
        filt=cols[6],
        info_raw=cols[7],
        fmt_raw=fmt_raw,
        sample_raw=sample_raw,
        raw_line=line,
    )


def validate_vcf(
    path: str | Path,
    contig_filter: set[str] | None = None,
    max_records: int | None = None,
) -> VCFValidationReport:
    """Validate VCF header, coordinates, alleles, and contig consistency in O(1) RAM."""
    p = Path(path)
    if not p.exists():
        return VCFValidationReport(
            path=str(p),
            size_bytes=0,
            sha256="",
            errors=[f"File not found: {p}"],
            status=GateStatus.FAIL,
        )

    sha256, size_bytes = compute_sha256_and_size(p)
    warnings: list[str] = []
    errors: list[str] = []
    contigs: set[str] = set()
    canon_filter = {canonicalize_contig(c) for c in contig_filter} if contig_filter else None

    fileformat: str | None = None
    has_chrom_header = False
    samples: list[str] = []
    total_records = 0
    malformed_records = 0
    non_monotonic = 0
    multiallelic = 0
    unnormalized = 0
    dup_positions = 0
    last_chrom: str | None = None
    last_pos: int = -1
    seen_chroms: set[str] = set()

    with open_text_auto(p) as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("##"):
                if m := _FILEFORMAT_RE.match(line):
                    fileformat = m.group(1)
                continue
            if line.startswith("#CHROM"):
                has_chrom_header = True
                cols = line.split("\t")
                if len(cols) < 8:
                    errors.append(f"Invalid #CHROM header column count: {len(cols)} (expected >= 8)")
                if len(cols) > 9:
                    samples = cols[9:]
                continue

            cols = line.split("\t")
            if len(cols) < 8:
                malformed_records += 1
                continue
            chrom = cols[0]
            if canon_filter is not None and canonicalize_contig(chrom) not in canon_filter:
                continue
            try:
                pos = int(cols[1])
            except ValueError:
                malformed_records += 1
                continue
            if pos < 1 or not cols[3]:
                malformed_records += 1
                continue
            ref = cols[3]
            alts = cols[4].split(",") if cols[4] and cols[4] != "." else []
            # Accept monomorphic/empty ALT='.' records per VCFv4.1–4.3 spec (matches parse_vcf_line)
            if not cols[4]:
                malformed_records += 1
                continue

            total_records += 1
            contigs.add(chrom)

            if chrom == last_chrom:
                if pos < last_pos:
                    non_monotonic += 1
                elif pos == last_pos:
                    dup_positions += 1
            else:
                if chrom in seen_chroms:
                    non_monotonic += 1
                seen_chroms.add(chrom)
            last_chrom = chrom
            last_pos = pos

            if len(alts) > 1:
                multiallelic += 1
            if any(is_unnormalized_allele(ref, a) for a in alts):
                unnormalized += 1

            if max_records is not None and total_records >= max_records:
                break

    ff_ok = fileformat in SUPPORTED_VCF_VERSIONS
    if not fileformat:
        errors.append("Missing ##fileformat header line.")
    elif not ff_ok:
        warnings.append(f"Unsupported or legacy VCF version: {fileformat} (supported: 4.1–4.3).")

    if not has_chrom_header:
        errors.append("Missing #CHROM header line.")
    if malformed_records > 0:
        errors.append(f"Detected {malformed_records} malformed VCF record(s).")
    if non_monotonic > 0:
        warnings.append(f"Detected {non_monotonic} out-of-order (non-monotonic) coordinate jump(s).")

    contig_style = classify_contig_style(contigs)
    if contig_style == "mixed":
        warnings.append("Mixed contig naming style detected (both 'chr'-prefixed and bare contigs).")

    if errors:
        status = GateStatus.FAIL
    elif warnings:
        status = GateStatus.WARN
    else:
        status = GateStatus.PASS

    return VCFValidationReport(
        path=str(p),
        size_bytes=size_bytes,
        sha256=sha256,
        fileformat=fileformat,
        fileformat_supported=ff_ok,
        has_chrom_header=has_chrom_header,
        samples=samples,
        total_records=total_records,
        malformed_records=malformed_records,
        non_monotonic_events=non_monotonic,
        contig_style=contig_style,
        unique_contigs=sorted(contigs),
        multiallelic_records=multiallelic,
        unnormalized_alleles=unnormalized,
        duplicate_positions=dup_positions,
        warnings=warnings,
        errors=errors,
        status=status,
    )
