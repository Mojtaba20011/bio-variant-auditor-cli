"""Exact 0-based half-open BED interval index with O(log M) overlap queries."""

from __future__ import annotations

from bisect import bisect_right
from dataclasses import dataclass, field
from pathlib import Path

from bio_variant_auditor.vcf_io import canonicalize_contig, open_text_auto


@dataclass
class BEDIndex:
    """Merged, sorted 0-based half-open [start, end) BED intervals keyed by canonical contig."""

    label: str
    path: str
    raw_interval_count: int = 0
    merged_interval_count: int = 0
    total_bp: int = 0
    _starts: dict[str, list[int]] = field(default_factory=dict)
    _ends: dict[str, list[int]] = field(default_factory=dict)
    _raw_contig_prefixes: dict[str, bool] = field(default_factory=dict)

    @classmethod
    def from_bed(
        cls,
        path: str | Path,
        label: str,
        contig_filter: set[str] | None = None,
    ) -> BEDIndex:
        """Load a .bed or .bed.gz file and build merged sorted interval arrays."""
        p = Path(path)
        canon_filter = {canonicalize_contig(c) for c in contig_filter} if contig_filter else None
        per_contig: dict[str, list[tuple[int, int]]] = {}
        raw_prefixes: dict[str, bool] = {}
        raw_count = 0

        with open_text_auto(p) as fh:
            for raw in fh:
                line = raw.strip()
                if not line or line.startswith(("#", "track", "browser")):
                    continue
                parts = line.split("\t")
                if len(parts) < 3:
                    continue
                raw_chrom = parts[0]
                canon = canonicalize_contig(raw_chrom)
                if canon_filter is not None and canon not in canon_filter:
                    continue
                try:
                    start = int(parts[1])
                    end = int(parts[2])
                except ValueError:
                    continue
                if end <= start or start < 0:
                    continue
                per_contig.setdefault(canon, []).append((start, end))
                raw_prefixes[canon] = raw_chrom.startswith("chr")
                raw_count += 1

        starts_map: dict[str, list[int]] = {}
        ends_map: dict[str, list[int]] = {}
        merged_count = 0
        total_bp = 0

        for canon, ivs in per_contig.items():
            ivs.sort()
            m_starts: list[int] = []
            m_ends: list[int] = []
            cur_s, cur_e = ivs[0]
            for s, e in ivs[1:]:
                if s <= cur_e:
                    if e > cur_e:
                        cur_e = e
                else:
                    m_starts.append(cur_s)
                    m_ends.append(cur_e)
                    total_bp += cur_e - cur_s
                    cur_s, cur_e = s, e
            m_starts.append(cur_s)
            m_ends.append(cur_e)
            total_bp += cur_e - cur_s
            starts_map[canon] = m_starts
            ends_map[canon] = m_ends
            merged_count += len(m_starts)

        return cls(
            label=label,
            path=str(p),
            raw_interval_count=raw_count,
            merged_interval_count=merged_count,
            total_bp=total_bp,
            _starts=starts_map,
            _ends=ends_map,
            _raw_contig_prefixes=raw_prefixes,
        )

    def overlaps_vcf_span(self, chrom: str, pos_1based: int, ref: str) -> tuple[bool, bool]:
        """Check exact overlap between 1-based closed VCF REF span and 0-based half-open BED.

        Returns:
            (overlaps: bool, contig_prefix_mismatch: bool)
        """
        canon = canonicalize_contig(chrom)
        vcf_has_chr = chrom.startswith("chr")
        bed_has_chr = self._raw_contig_prefixes.get(canon)
        mismatch = bed_has_chr is not None and bed_has_chr != vcf_has_chr

        starts = self._starts.get(canon)
        if not starts:
            return False, mismatch
        ends = self._ends[canon]

        # Convert VCF 1-based closed [POS, POS + len(REF) - 1]
        # to BED 0-based half-open [POS - 1, POS - 1 + len(REF))
        q_start = pos_1based - 1
        q_end = q_start + max(1, len(ref))

        idx = bisect_right(starts, q_end - 1) - 1
        if idx >= 0 and ends[idx] > q_start:
            return True, mismatch
        return False, mismatch
