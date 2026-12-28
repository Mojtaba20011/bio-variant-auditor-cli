# Architecture — `bio-variant-auditor-cli` (`bva`)

## 1. Design Goals

- **Zero-Trust, Audit-First Execution:** Never silently drop records, hide contig-prefix mismatches (`chr17` vs. `17`), or overstate normalization modes.
- **Constant-Memory Streaming (`O(1)` RAM) for `validate`, `audit`, and `normalize`:** Process multi-gigabyte plain `.vcf` and gzip-compressed `.vcf.gz` files line-by-line without loading full variant tables into memory. *(Note: `bva diff` materializes biallelic key sets in memory for set intersection — `O(N)` RAM in the number of unique alleles.)*
- **Cross-Platform Pure Python (No C Compiler Required):** Zero dependency on `pysam`/`cyvcf2`/`htslib`, enabling instant `pip install` on Windows, Linux, and macOS (Python `3.11–3.14`).
- **Deterministic CI Automation:** Typed Pydantic v2 schemas, structured JSON/TSV outputs, and explicit exit codes (`0=PASS`, `2=WARN`, `1=FAIL`).

## 2. Module Boundaries (`src/bio_variant_auditor/`)

```mermaid
flowchart LR
    CLI["cli.py\n(Typer + Rich)"] --> IO["vcf_io.py\nStreaming VCF/VCF.GZ + SHA-256"]
    CLI --> BED["bed_io.py\n0-based half-open bisect index"]
    CLI --> NORM["normalize.py\nTan et al. trim + optional FASTA"]
    CLI --> FOR["forensics.py\nTi/Tv, Fisher SB, FFPE/8-oxoG, QG1–QG5"]
    CLI --> DIFF["diff.py\nNaive vs. Normalized Concordance"]
    FOR --> MOD["models.py\nPydantic v2 Schemas & Exit Codes"]
    NORM --> MOD
    DIFF --> MOD
    MOD --> REP["report.py\nRich / JSON / TSV / HTML"]
    REP --> PLOT["plotting.py\n4 Q1 Figs (300 DPI PNG + SVG)"]
```

| Module | Responsibility | Key Algorithmic / Safety Detail |
|---|---|---|
| `models.py` | Pydantic v2 schemas & gate thresholds | Maps `GateStatus` → exit codes (`PASS=0`, `WARN=2`, `FAIL=1`). |
| `vcf_io.py` | Streaming reader & validator (`VCFv4.1–4.3`) | Auto-detects gzip magic bytes (`\x1f\x8b`); computes streaming `SHA-256`. |
| `bed_io.py` | Interval stratification index | Converts 1-based closed VCF `[POS, POS+len(REF)-1]` to 0-based half-open `[POS-1, POS-1+len(REF))` and merges overlapping intervals for `O(log M)` `bisect_right` queries. |
| `normalize.py` | Parsimonious allele normalization | Implements Tan, Abecasis & Kang (2015) right/left trim + multi-allelic `Number=A`/`R` remapping. Transparently tags `trimmed_only` vs. `left_aligned_fasta`. |
| `forensics.py` | Sample QC & `PASS` artifact screening | Exact two-sided Fisher's exact test (`scipy.stats.fisher_exact`) for strand bias; explicitly tags `orientation_F1R2_F2R1` vs. `strand_proxy` vs. `unavailable`. |
| `diff.py` | Concordance & false-negative rescue | Computes naive vs. canonical normalized Jaccard similarity and tracks contig-prefix drift. |
| `report.py` | Console/file reporting | Rich tables, structured JSON, flagged-variant TSV, zero-CDN standalone HTML with base64 PNGs. |
| `plotting.py` | Publication figures | Okabe-Ito colorblind-safe palette, 300 DPI PNG + pure editable vector SVG (`svg.fonttype = "none"`). |
| `cli.py` | User-facing Typer CLI | Exposes `bva validate`, `audit`, `normalize`, `diff`, `benchmark`. |

## 3. Known Architectural Trade-Offs

- **Pure Python vs. `htslib` (`pysam`/`cyvcf2`):** Pure Python trades raw C-level speed and `.tbi` random-access indexing for zero-friction Windows/Linux installation and full Python 3.14 compatibility.
- **Without `--fasta`:** Default normalization runs in `trimmed_only` mode (resolving padding and multi-allelic sites) and does not left-align indels across tandem repeats unless `--fasta` is provided.
- **Single-Sample Focus:** Current `FORMAT` parsing audits the primary sample column (`cols[9]`); multi-sample cohort aggregation is planned for a future release.
