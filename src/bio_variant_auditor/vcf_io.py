"""Streaming VCF/VCF.GZ reader, single-pass hasher, build detector, and spec validator."""

from __future__ import annotations

import gzip
import hashlib
import io
import re
from collections.abc import Callable, Iterator
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal, TextIO

from bio_variant_auditor.models import GateStatus, VCFValidationReport

SUPPORTED_VCF_VERSIONS = frozenset({"VCFv4.1", "VCFv4.2", "VCFv4.3"})
_FILEFORMAT_RE = re.compile(r"^##fileformat=(VCFv\d+\.\d+)\s*$")
_REFERENCE_RE = re.compile(r"^##reference=(.+?)\s*$")
_CANONICAL_BASES = frozenset("ACGTN*")

# Authoritative GRCh38 vs GRCh37 canonical chromosome lengths for deterministic build inference.
_BUILD_CONTIG_LENGTHS: dict[str, dict[str, int]] = {
    "GRCh38": {"1": 248956422, "10": 133797422, "17": 83257441, "2": 242193529, "X": 156040895},
    "GRCh37": {"1": 249250621, "10": 135534747, "17": 81195210, "2": 243199373, "X": 155270560},
}


@dataclass(slots=True)
class VCFHeader:
    """Parsed VCF header metadata."""

    fileformat: str | None = None
    raw_lines: list[str] = field(default_factory=list)
    reference_header: str | None = None
    contig_lengths: dict[str, int] = field(default_factory=dict)
    contig_assemblies: set[str] = field(default_factory=set)
    detected_genome_build: Literal["GRCh38", "GRCh37", "unknown"] = "unknown"
    samples: list[str] = field(default_factory=list)
    info_number: dict[str, str] = field(default_factory=dict)
    format_number: dict[str, str] = field(default_factory=dict)
    chrom_line: str | None = None


@dataclass(slots=True)
class VCFRecord:
    """Lightweight representation of a single VCF data row (supports multi-sample)."""

    chrom: str
    pos: int
    vid: str
    ref: str
    alts: list[str]
    qual: float | None
    filt: str
    info_raw: str
    fmt_raw: str | None
    samples_raw: list[str]
    raw_line: str

    @property
    def sample_raw(self) -> str | None:
        """Backward-compatible accessor for the primary (first) sample column."""
        return self.samples_raw[0] if self.samples_raw else None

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

    def parse_format_sample(self, sample_idx: int = 0) -> dict[str, str]:
        """Parse FORMAT and the selected sample column lazily."""
        if not self.fmt_raw or sample_idx < 0 or sample_idx >= len(self.samples_raw):
            return {}
        keys = self.fmt_raw.split(":")
        vals = self.samples_raw[sample_idx].split(":")
        return dict(zip(keys, vals, strict=False))


class _HashingRawStream(io.RawIOBase):
    """Binary stream wrapper computing SHA-256 and exact byte length while reading."""

    def __init__(self, raw: io.BufferedReader) -> None:
        self._raw = raw
        self._hasher = hashlib.sha256()
        self.bytes_read = 0
        self.eof_reached = False

    def readable(self) -> bool:
        return True

    def read(self, size: int = -1) -> bytes:
        data = self._raw.read(size)
        if data:
            self._hasher.update(data)
            self.bytes_read += len(data)
        else:
            self.eof_reached = True
        return data

    def readinto(self, b: bytearray | memoryview) -> int:
        n = self._raw.readinto(b)
        if n:
            view = memoryview(b)[:n]
            self._hasher.update(view)
            self.bytes_read += n
            return n
        self.eof_reached = True
        return 0

    def hexdigest(self) -> str:
        return self._hasher.hexdigest()

    def close(self) -> None:
        self._raw.close()
        super().close()


def open_text_auto(path: str | Path) -> TextIO:
    """Open plain-text or gzip-compressed VCF/BED/FASTA files cleanly."""
    p = Path(path)
    with p.open("rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(p, mode="rt", encoding="utf-8", errors="replace")
    return p.open(mode="rt", encoding="utf-8", errors="replace")


@contextmanager
def open_text_auto_with_hash(
    path: str | Path,
) -> Iterator[tuple[TextIO, Callable[[], tuple[str, int]]]]:
    """Open plain-text or gzip file while computing streaming SHA-256 in a single pass.

    If the caller stops before EOF (e.g., `max_records`), the returned resolver falls back
    to draining/hashing the full file so the reported SHA-256 is always complete.
    """
    p = Path(path)
    raw_fh = p.open("rb")
    magic = raw_fh.read(2)
    raw_fh.seek(0)
    hash_stream = _HashingRawStream(raw_fh)
    buffered = io.BufferedReader(hash_stream, buffer_size=1024 * 1024)
    text_fh: TextIO
    if magic == b"\x1f\x8b":
        gz = gzip.GzipFile(fileobj=buffered, mode="rb")
        text_fh = io.TextIOWrapper(gz, encoding="utf-8", errors="replace")
    else:
        text_fh = io.TextIOWrapper(buffered, encoding="utf-8", errors="replace")

    def _get_hash_and_size() -> tuple[str, int]:
        if not hash_stream.eof_reached:
            # Drain remaining raw bytes only if caller exited early before EOF
            while chunk := hash_stream.read(1024 * 1024):
                _ = chunk
        return hash_stream.hexdigest(), hash_stream.bytes_read

    try:
        yield text_fh, _get_hash_and_size
    finally:
        text_fh.close()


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


def _parse_contig_meta(line: str) -> tuple[str, int | None, str | None] | None:
    if "<" not in line or ">" not in line:
        return None
    inner = line[line.index("<") + 1 : line.rindex(">")]
    m_id = re.search(r"(?:^|,)ID=([^,>]+)", inner)
    if not m_id:
        return None
    m_len = re.search(r"(?:^|,)length=(\d+)", inner)
    m_asm = re.search(r"(?:^|,)assembly=([^,>]+)", inner)
    length = int(m_len.group(1)) if m_len else None
    assembly = m_asm.group(1).strip().strip('"') if m_asm else None
    return m_id.group(1), length, assembly


def infer_genome_build(
    reference_header: str | None,
    contig_lengths: dict[str, int],
    contig_assemblies: set[str] | None = None,
) -> Literal["GRCh38", "GRCh37", "unknown"]:
    """Deterministically infer GRCh38 vs GRCh37 from VCF header metadata.

    Returns 'unknown' whenever metadata is missing or ambiguous.
    """
    candidates: set[str] = set()

    # 1. Explicit assembly/reference strings
    markers: list[str] = []
    if reference_header:
        markers.append(reference_header.lower())
    if contig_assemblies:
        markers.extend(a.lower() for a in contig_assemblies)
    for txt in markers:
        if any(tok in txt for tok in ("grch38", "hg38", "b38")):
            candidates.add("GRCh38")
        if any(tok in txt for tok in ("grch37", "hg19", "b37", "hs37d5")):
            candidates.add("GRCh37")

    # 2. Canonical contig length signatures (high-confidence)
    for build, sig in _BUILD_CONTIG_LENGTHS.items():
        for canon_c, exp_len in sig.items():
            if contig_lengths.get(canon_c) == exp_len:
                candidates.add(build)

    if len(candidates) == 1:
        val = next(iter(candidates))
        return "GRCh38" if val == "GRCh38" else "GRCh37"
    return "unknown"


def update_header_from_line(header: VCFHeader, line: str) -> None:
    """Populate a VCFHeader from a single `##...` or `#CHROM` header line."""
    if line.startswith("##"):
        header.raw_lines.append(line)
        if m := _FILEFORMAT_RE.match(line):
            header.fileformat = m.group(1)
        elif m_ref := _REFERENCE_RE.match(line):
            header.reference_header = m_ref.group(1)
        elif line.startswith("##contig="):
            if meta := _parse_contig_meta(line):
                cid, clen, casm = meta
                if clen is not None:
                    header.contig_lengths[canonicalize_contig(cid)] = clen
                if casm:
                    header.contig_assemblies.add(casm)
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
        header.detected_genome_build = infer_genome_build(
            header.reference_header,
            header.contig_lengths,
            header.contig_assemblies,
        )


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
    """Normalize contig naming style within the same genome build (chr17 -> 17, chrM/MT -> MT).

    Important: This does NOT liftover or convert coordinates between GRCh37 and GRCh38.
    """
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

    Note: Caller should consume the iterator promptly so the underlying file handle closes.
    """
    fh = open_text_auto(path)
    header = VCFHeader()
    first_data_line: str | None = None

    for raw in fh:
        line = raw.rstrip("\r\n")
        if not line:
            continue
        if line.startswith("#"):
            update_header_from_line(header, line)
        else:
            first_data_line = line
            break

    header.detected_genome_build = infer_genome_build(
        header.reference_header,
        header.contig_lengths,
        header.contig_assemblies,
    )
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
    if pos < 1 or not cols[3] or not cols[4]:
        return None
    qual: float | None = None
    if cols[5] != ".":
        try:
            qual = float(cols[5])
        except ValueError:
            qual = None
    alts = cols[4].split(",") if cols[4] and cols[4] != "." else []
    fmt_raw = cols[8] if len(cols) > 8 else None
    samples_raw = cols[9:] if len(cols) > 9 else []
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
        samples_raw=samples_raw,
        raw_line=line,
    )


def validate_vcf(
    path: str | Path,
    contig_filter: set[str] | None = None,
    max_records: int | None = None,
) -> VCFValidationReport:
    """Validate VCF header, coordinates, alleles, build metadata, and SHA-256 in a single pass."""
    p = Path(path)
    if not p.exists():
        return VCFValidationReport(
            path=str(p),
            size_bytes=0,
            sha256="",
            errors=[f"File not found: {p}"],
            status=GateStatus.FAIL,
        )

    warnings: list[str] = []
    errors: list[str] = []
    contigs: set[str] = set()
    canon_filter = {canonicalize_contig(c) for c in contig_filter} if contig_filter else None

    header = VCFHeader()
    has_chrom_header = False
    total_records = 0
    malformed_records = 0
    sample_col_mismatches = 0
    non_monotonic = 0
    multiallelic = 0
    unnormalized = 0
    dup_positions = 0
    last_chrom: str | None = None
    last_pos: int = -1
    seen_chroms: set[str] = set()

    with open_text_auto_with_hash(p) as (fh, get_hash):
        for raw in fh:
            line = raw.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("##"):
                update_header_from_line(header, line)
                continue
            if line.startswith("#CHROM"):
                has_chrom_header = True
                update_header_from_line(header, line)
                cols = line.split("\t")
                if len(cols) < 8:
                    errors.append(f"Invalid #CHROM header column count: {len(cols)} (expected >= 8)")
                continue

            cols = line.split("\t")
            if len(cols) < 8:
                malformed_records += 1
                continue
            if header.samples and (len(cols) - 9) != len(header.samples):
                malformed_records += 1
                sample_col_mismatches += 1
                continue
            chrom = cols[0]
            if canon_filter is not None and canonicalize_contig(chrom) not in canon_filter:
                continue
            try:
                pos = int(cols[1])
            except ValueError:
                malformed_records += 1
                continue
            if pos < 1 or not cols[3] or not cols[4]:
                malformed_records += 1
                continue
            ref = cols[3]
            alts = cols[4].split(",") if cols[4] and cols[4] != "." else []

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
        sha256, size_bytes = get_hash()

    detected_build = infer_genome_build(
        header.reference_header,
        header.contig_lengths,
        header.contig_assemblies,
    )
    ff_ok = header.fileformat in SUPPORTED_VCF_VERSIONS
    if not header.fileformat:
        errors.append("Missing ##fileformat header line.")
    elif not ff_ok:
        warnings.append(f"Unsupported or legacy VCF version: {header.fileformat} (supported: 4.1–4.3).")

    if not has_chrom_header:
        errors.append("Missing #CHROM header line.")
    if malformed_records > 0:
        msg = f"Detected {malformed_records} malformed VCF record(s)."
        if sample_col_mismatches > 0:
            msg += f" ({sample_col_mismatches} sample column count mismatch(es))."
        errors.append(msg)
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
        fileformat=header.fileformat,
        fileformat_supported=ff_ok,
        has_chrom_header=has_chrom_header,
        reference_header=header.reference_header,
        detected_genome_build=detected_build,
        samples=header.samples,
        total_records=total_records,
        malformed_records=malformed_records,
        sample_column_mismatches=sample_col_mismatches,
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
