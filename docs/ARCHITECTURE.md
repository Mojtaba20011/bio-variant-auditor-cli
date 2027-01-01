# Architecture — `bio-variant-auditor-cli` (`bva` v1.1.0)

## 1. Design Goals

- **Zero-Trust, Audit-First Execution:** Never emit `PASS` for un-evaluated gates (`QG4`/`QG5` use `NOT_ASSESSED`), never silently drop samples in multi-sample VCFs, and never silently compare differing genome builds.
- **Honest Memory Complexity:**
  - `bva validate`: `O(1)` RAM, single-pass streaming with incremental `SHA-256`.
  - `bva normalize`: `O(1)` RAM in record count; `O(C)` byte-offset index on uncompressed FASTA (`.fai` or auto-scanned); `in_memory` fallback only for `.fa.gz`.
  - `bva audit`: Single-pass streaming + bounded `100,000`-item Vitter Algorithm R Reservoir Sampler + merged in-memory `BEDIndex` (~96 MB peak on GRCh38 `LowMap` + `SegDup`).
  - `bva diff`: `O(N)` RAM in unique canonical alleles.
- **Cross-Platform Pure Python (No C Compiler Required):** Zero dependency on `pysam`/`cyvcf2`/`htslib` on Windows, Linux, and macOS (Python `3.11–3.14`).
- **Deterministic CI Automation:** Typed Pydantic v2 schemas, JSON/TSV/Tactile Black HTML outputs, and exit codes (`0=PASS/NOT_ASSESSED`, `2=WARN`, `1=FAIL`).

## 2. Module Boundaries (`src/bio_variant_auditor/`)

| Module | Responsibility | Key Safety / Algorithmic Detail |
|---|---|---|
| `models.py` | Pydantic v2 schemas & gate statuses | Adds `GateStatus.NOT_ASSESSED`, `low_vaf_pass_count`, genome-build fields, and sampling metadata. |
| `vcf_io.py` | Streaming reader & single-pass hasher | Multi-sample `samples_raw`, `_HashingRawStream`, deterministic `infer_genome_build()`, sample-column count validation. |
| `bed_io.py` | Interval stratification index | 1-based closed VCF to 0-based half-open `[start, end)` conversion with merged `bisect_right` queries. |
| `normalize.py` | Multi-sample Tan et al. (2015) normalizer | `Number=A`/`R`/`G` (`PL`/`GL`/`GP`) remapping (diploid + haploid; clears invalid cardinality), `.fai`-indexed FASTA, `ref_mismatch_policy` (`error`/`skip`/`warn`). |
| `forensics.py` | Single-pass sample QC & screening | Required `--sample` for multi-sample VCFs, `--strict-gates`, Reservoir Sampling (100k), active `min_vaf` (`LOW_VAF`), `QG4`/`QG5` `NOT_ASSESSED`. |
| `diff.py` | Concordance & representation recovery | Rejects `GRCh37`-vs-`GRCh38` mismatch by default (`--allow-build-mismatch` opt-in). |
| `report.py` | Rich / JSON / TSV / HTML reporting | DocOnce Tactile Black theme with borderless inline `<code>` for both portfolio and single-audit HTML. |
| `plotting.py` | Q1 publication figures | 300 DPI PNG + editable SVG (`svg.fonttype="none"`), 4-state gate matrix, noisy binomial cloud, dual throughput curves. |
| `cli.py` | Typer CLI entrypoint | Exposes `bva validate`, `audit`, `normalize`, `diff`, `benchmark` with clean `ValueError` handling. |
