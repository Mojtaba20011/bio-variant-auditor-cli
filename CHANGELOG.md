# Changelog

All notable changes to `bio-variant-auditor-cli` (`bva`) are documented in this file.

## [1.1.0] - 2027-01-01 (Beta / Research Use Only)

### Added
- Full multi-sample VCF support in `bva normalize` (remaps `GT`, `Number=A`, `Number=R`, and `Number=G` across all sample columns) and explicit `--sample <NAME>` requirement in `bva audit`.
- VCFv4.2/4.3 `Number=G` (`PL`/`GL`/`GP`) remapping for diploid and haploid genotypes; unsupported ploidy/cardinality safely cleared to `.` with counters and warnings.
- `GateStatus.NOT_ASSESSED` for un-evaluated `QG4` (no strand/orientation tags) and `QG5` (no `--bed`), plus `--strict-gates` to promote `QG4=NOT_ASSESSED` to `WARN` (exit `2`).
- Pure-Python `.fai`-indexed / auto-scanned byte-offset `ReferenceFASTA` (zero sequence RAM on uncompressed FASTA) and mandatory `REF`-vs-FASTA verification (`--ref-mismatch error|skip|warn`).
- Deterministic genome-build inference (`GRCh38`/`GRCh37`/`unknown`) from header metadata and `bva diff` mismatch guard (`--allow-build-mismatch`).
- Single-pass `SHA-256` hashing stream inside `validate_vcf()` and `audit_vcf()`, plus deterministic Vitter Algorithm R Reservoir Sampling (`100,000` cap) for unbiased `DP`/`VAF` quantiles.
- Active `min_vaf` threshold wiring emitting `LOW_VAF` flags and `low_vaf_pass_count`.
- Upgraded benchmarks: real GIAB `CMRG`/`HG002` round-trip idempotency (H1), matched `CMRG.bed` control & `Callable_v421` coverage (H2), noisy binomial negative controls + multi-regime Strong/Moderate/Borderline stress panel labeled `CONTEXT_OR_PROXY_DEPENDENT` (H3), and dual `stream_vcf()` vs. full `audit_vcf()` throughput sweep.
- `Dockerfile`, `demo_multisample.vcf`, `demo_clean_pass.vcf`, tracked sample client report `results/demo_audit/`, Tactile Black single-audit HTML, and `--verify-lock` in CI.

### Changed
- Package classifier updated from `Production/Stable` to `Development Status :: 4 - Beta`.
- Replaced blanket `O(1)-RAM` claims with exact per-command memory complexity documentation.
- Renamed H1 `"False Negative Rescue"` prose to `"Representation-Mismatch Recovery"`.
- Fixed `canonicalize_contig` docstring to clarify it does not liftover coordinates across genome builds.

## [1.0.0] - 2026-12-27

### Added
- Initial PEP 621 release with streaming VCF parser, BED annotator, Tan et al. (2015) trimmer, forensic QC gates `QG1`–`QG5`, concordance diff engine, HTML report, and 4 publication figures.
