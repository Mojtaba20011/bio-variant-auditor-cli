# CLI Reference — `bva` (`bio-variant-auditor` v1.1.0)

Both `bva` and `python -m bio_variant_auditor` expose identical commands.

## Deterministic CI Exit Codes

| Exit Code | Status | Meaning |
|---:|---|---|
| `0` | `PASS` / `NOT_ASSESSED` | No `FAIL`/`WARN` gates. Un-evaluated gates (e.g., `QG4` without strand tags or `QG5` without `--bed`) are listed in `not_assessed_gates`. |
| `2` | `WARN` | No `FAIL` gates, at least one warning (or `QG4=NOT_ASSESSED` under `--strict-gates`). |
| `1` | `FAIL` | Hard failure, missing/malformed input, multi-sample `audit` without `--sample`, `REF` mismatch under default policy, or genome-build mismatch in `diff`. |

---

## Subcommands

### 1. `bva validate <VCF>`
Single-pass validation of `VCFv4.1–4.3` headers, detected genome build, sample-column counts, coordinate monotonicity, malformed records, contig naming style, and `SHA-256`.

### 2. `bva audit <VCF>`
Single-pass streaming forensic audit across `QG1–QG5` with bounded `100,000`-item Reservoir Sampling for `DP`/`VAF`.

| Flag | Description |
|---|---|
| `--bed, -b LABEL=PATH` | Repeatable BED stratification layer (`.bed` or `.bed.gz`). |
| `--sample, -s NAME` | Target sample name (required for multi-sample VCFs). |
| `--strict-gates` | Promote `QG4 NOT_ASSESSED` (missing strand/orientation fields) to `WARN` (exit `2`). |
| `--config, -c PATH` | JSON file overriding `AuditThresholds` (including active `min_vaf`). |
| `--out-dir, -o PATH` | Write `audit_report.json`, `flagged_variants.tsv`, and Tactile Black `audit_report.html`. |
| `--json` | Emit full Pydantic JSON report to stdout. |
| `--html / --no-html` | Toggle HTML report output when `--out-dir` is set. |
| `--contig NAME` | Repeatable canonicalized contig filter (`chr17` matches `17`). |

### 3. `bva normalize <VCF> -o <OUT_VCF>`
Tan et al. (2015) normalization and multi-allelic splitting with `Number=A`/`R`/`G` (`PL`/`GL`/`GP`) remapping across **all** sample columns.

| Flag | Description |
|---|---|
| `--fasta, -f PATH` | Reference FASTA (uses `.fai` disk index or auto-scans byte offsets on uncompressed files). |
| `--ref-mismatch {error,skip,warn}` | Policy when VCF `REF` disagrees with `--fasta` (default: `error`). |
| `--split-multiallelic / --no-split-multiallelic` | Toggle multi-allelic decomposition (default: split). |
| `--json` | Emit JSON `NormalizationStats`. |

### 4. `bva diff <VCF_A> <VCF_B>`
Compares naive `CHROM:POS:REF:ALT` keys vs. canonical normalized biallelic keys (`O(N)` RAM).

| Flag | Description |
|---|---|
| `--fasta, -f PATH` | Optional reference FASTA for left-aligned comparison. |
| `--allow-build-mismatch` | Allow comparing differing detected genome builds (`GRCh37` vs `GRCh38`). |
| `--ref-mismatch {error,skip,warn}` | Policy when VCF `REF` disagrees with `--fasta` (default: `error`). |
| `--out-tsv PATH` | Write discordant canonical keys to TSV. |
| `--json` | Emit JSON `DiffSummary`. |

### 5. `bva benchmark`
Runs `benchmarks/run_portfolio_benchmark.py`.
