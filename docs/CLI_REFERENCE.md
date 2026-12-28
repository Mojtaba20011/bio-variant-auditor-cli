# CLI Reference — `bva` (`bio-variant-auditor`)

Both `bva` and `python -m bio_variant_auditor` expose identical commands.

## Deterministic CI Exit Codes

| Exit Code | Status | Meaning |
|---:|---|---|
| `0` | `PASS` | All evaluated quality gates (`QG1–QG5`) passed. |
| `2` | `WARN` | No `FAIL` gates, at least one warning (e.g., mixed contigs, unnormalized alleles, mild artifact/blind-spot rate). |
| `1` | `FAIL` | At least one hard failure (missing/malformed VCF, severe `PASS` artifact burden, or high blind-spot rate). |

---

## Subcommands

### 1. `bva validate <VCF>`
Validates `VCFv4.1–4.3` headers, coordinate monotonicity, malformed records, contig naming style, multi-allelic/unnormalized counts, and computes `SHA-256`.

```bash
bva validate data/fixtures/demo_clinical.vcf
bva validate data/fixtures/demo_clinical.vcf --json
```

### 2. `bva audit <VCF>`
Runs the full `O(1)`-RAM forensic audit across `QG1–QG5`.

```bash
bva audit data/fixtures/demo_clinical.vcf \
  --bed LowMap=data/fixtures/demo_regions.bed \
  --out-dir results/demo_audit
```

| Flag | Description |
|---|---|
| `--bed, -b LABEL=PATH` | Repeatable BED stratification layer (`.bed` or `.bed.gz`). |
| `--config, -c PATH` | Optional JSON file overriding `AuditThresholds` defaults. |
| `--out-dir, -o PATH` | Directory to write `audit_report.json`, `flagged_variants.tsv`, and `audit_report.html`. |
| `--json` | Print full Pydantic JSON report to stdout. |
| `--html / --no-html` | Toggle standalone HTML generation when `--out-dir` is supplied. |
| `--contig NAME` | Repeatable contig filter (canonicalized: `chr17` matches `17`). |

### 3. `bva normalize <VCF> -o <OUT_VCF>`
Runs Tan, Abecasis & Kang (2015) parsimonious trimming and multi-allelic splitting with `Number=A`/`Number=R` INFO/FORMAT remapping.

```bash
bva normalize data/fixtures/demo_clinical.vcf -o normalized.vcf
bva normalize input.vcf -o left_aligned.vcf --fasta ref.fa --json
```

### 4. `bva diff <VCF_A> <VCF_B>`
Compares naive `CHROM:POS:REF:ALT` matching against canonical normalized biallelic matching.

```bash
bva diff data/fixtures/demo_clinical.vcf normalized.vcf --json --out-tsv discordant.tsv
```

### 5. `bva benchmark`
Executes `benchmarks/run_portfolio_benchmark.py` (verifying GRCh38 `ClinVar` + `GIAB` SHA-256 checksums, generating figures and `results/report.html`).

---

## Quality Gates (`QG1–QG5`)

| Gate ID | Checks | Default Thresholds |
|---|---|---|
| `QG1_FORMAT_PROVENANCE` | `##fileformat` (`VCFv4.1–4.3`), `#CHROM`, malformed rows, monotonicity, `SHA-256` | `malformed=0` |
| `QG2_CONTIG_NORMALIZATION` | Contig style (`chr`/`bare`/`mixed`), unnormalized allele rate, multi-allelic rate | `unnorm <= 1%`, `multi <= 5%` |
| `QG3_SAMPLE_QC` | `Ti/Tv` (if `SNVs >= 20`), `Het/Hom`, median `DP`, missing `GT` rate | `Ti/Tv in [1.8, 3.5]`, `miss_GT <= 5%` |
| `QG4_ARTIFACT_SCREEN` | `PASS` Fisher strand bias (`p < 0.01`, skew `>= 90%`), low-VAF `FFPE` (`C>T`/`G>A`), `8-oxoG` (`G>T`/`C>A`) | `warn >= 1%`, `fail >= 10%` |
| `QG5_STRATIFICATION_RISK` | Exact 0-based half-open union overlap across supplied BED layers | `warn >= 5%`, `fail >= 25%` |
