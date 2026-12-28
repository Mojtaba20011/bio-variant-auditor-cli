# Changelog

All notable changes to `bio-variant-auditor-cli` (`bva`) are documented in this file.

## [1.0.0] - 2026-12-27

### Added
- Installable PEP 621 Python package (`src/bio_variant_auditor/`) with Typer + Rich CLI (`bva` and `bio-variant-auditor`).
- Constant-memory `O(1)`-RAM streaming VCF/VCF.GZ parser & validator supporting `VCFv4.1`, `VCFv4.2`, and `VCFv4.3` with streaming SHA-256 verification.
- Exact `0-based half-open` BED interval annotator with merged-interval binary search (`bisect_right`) and explicit contig-prefix mismatch tracking (`chr17` vs. `17`).
- Pure-Python Tan, Abecasis & Kang (2015) parsimonious allele normalizer with multi-allelic decomposition (`Number=A`/`Number=R` INFO/FORMAT remapping) and optional `--fasta` left-alignment.
- Forensic sample QC and artifact screening engine: `Ti/Tv`, `Het/Hom`, `DP`/`VAF` quantiles, exact Fisher strand-bias test (`ADF`/`ADR`/`SB`), and low-VAF `FFPE` (`C>T`/`G>A`) & `8-oxoG` (`G>T`/`C>A`) orientation/strand screening across quality gates `QG1`–`QG5`.
- Concordance diff engine (`bva diff`) comparing naive exact matching vs. normalized canonical matching with silent false-negative rescue reporting.
- Structured JSON/TSV outputs, Rich terminal tables, deterministic CI exit codes (`0=PASS`, `2=WARN`, `1=FAIL`), standalone HTML report, and 4 Q1 publication figures (300 DPI PNG + pure editable SVG).
- Full `pytest` unit/integration suite, Ruff lint config, Conda `environment.yml`, pinned `requirements.txt`, GitHub Actions matrix CI (`.github/workflows/ci.yml`), and Zero-Trust audit reports.
