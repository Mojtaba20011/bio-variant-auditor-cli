# `bio-variant-auditor-cli` (`bva` v1.1.0)

![Status](https://img.shields.io/badge/Status-Beta%20(Research%20Use%20Only)-0072B2)
![Python](https://img.shields.io/badge/Python-3.11%E2%80%933.14-0072B2)
![CLI](https://img.shields.io/badge/CLI-Typer%20%7C%20Rich%20%7C%20Pydantic%20v2-805AD5)
![Tests](https://img.shields.io/badge/pytest-54%2F54%20Passing-2F855A)
![Lint](https://img.shields.io/badge/ruff-0%20Errors-2F855A)
![License](https://img.shields.io/badge/License-MIT-lightgrey)

> **Research Use Only (RUO).** `bva` screens VCF integrity, allele representation, and artifact-suspect read patterns (`STRAND_BIAS`, `FFPE_SUSPECT`, `OXOG_SUSPECT`). It does **not** perform clinical variant interpretation, diagnosis, or genome-build liftover.

> **Interactive Reports:** [Benchmark Report (GitHub Pages)](https://mojtaba20011.github.io/bio-variant-auditor-cli/) · Local: [`results/report.html`](./results/report.html) · Sample Single-VCF Audit: [`results/demo_audit/audit_report.html`](./results/demo_audit/audit_report.html)

---

## 1. Project Overview

`bio-variant-auditor-cli` (`bva`) is an audit-first pure-Python command-line toolkit for pre-interpretation clinical and somatic VCF quality control. It runs on Windows, Linux, and macOS with no C compiler or `htslib` dependency and returns deterministic CI exit codes (`0=PASS/NOT_ASSESSED`, `2=WARN`, `1=FAIL`).

### What this workflow delivers

- **Inputs:** Plain `.vcf` or gzipped `.vcf.gz` (single- or multi-sample), optional stratification `.bed`/`.bed.gz` layers, and optional reference `.fa`/`.fasta` (auto-indexed via `.fai` byte offsets).
- **Quality gates (`QG1` to `QG5`):** Format/provenance and genome build (`QG1`), contig-style and allele normalization (`QG2`), sample `Ti/Tv`, depth, missing GT, and `LOW_VAF` (`QG3`), `PASS` strand/orientation artifact screening (`QG4`), and `LowMap`/`SegDup` BED overlap (`QG5`). Un-evaluated gates report **`NOT_ASSESSED`**, never false `PASS`.
- **Deliverables:** `audit_report.json`, `flagged_variants.tsv`, standalone Tactile Black `audit_report.html`, normalized multi-sample VCFs with remapped `Number=A`/`R`/`G` fields, and `bva diff` concordance TSVs.

---

## 2. Biological Question

Downstream variant interpretation pipelines often assume that any call labeled `FILTER=PASS` is ready for clinical or biological reasoning. In practice, three silent failure modes routinely pass through standard workflows:

1. **Representation and naming drift:** Bare vs. `chr`-prefixed contigs (`17` vs. `chr17`), padded alleles, and multi-allelic records cause valid variants to miss database or truth-set matches during concordance comparisons.
2. **Mappability and duplication blind spots:** Medically relevant genes often contain paralogous sequences, segmental duplications (`SegDup`), and low-mappability regions (`LowMap`) where short-read callers either lose variants or produce unreliable calls.
3. **Pre-analytical and sequencing artifacts inside `PASS` calls:** Formalin fixation (`FFPE` `C>T`/`G>A`), oxidative damage (`8-oxoG` `G>T`/`C>A`), and extreme strand bias can survive default filters at low variant allele frequency (VAF) and masquerade as somatic variants.

The central question evaluated in this repository is whether a lightweight, pure-Python pre-interpretation auditor can reliably detect representation mismatches, quantify blind-spot enrichment across GRCh38 truth sets, and screen artifact-suspect read patterns without silently passing un-evaluated data or overstating clinical validity.

---

## 3. Dataset

All 7 public GRCh38 benchmark inputs are fetched and SHA-256-verified by [`benchmarks/fetch_benchmark_data.py`](./benchmarks/fetch_benchmark_data.py) and recorded in `data/raw/download_manifest.json`:

| Dataset file | Build / format | Size (bytes) | Benchmark role |
|---|---|---:|---|
| `clinvar.vcf.gz` | GRCh38 / `VCFv4.1` (bare contigs) | `202,509,693` | H1 (`chr17+chr10`: `452,460` non-empty-ALT records; `152` empty-ALT skipped) |
| `HG002_GRCh38_CMRG_smallvar_v1.00.vcf.gz` | GRCh38 / `VCFv4.2` (`chr`-prefixed) | `231,237` | H1 real round-trip & H2 (273 challenging genes: `27,939` PASS) |
| `HG002_GRCh38_CMRG_smallvar_v1.00.bed` | GRCh38 / 0-based BED | `61,538` | H2 matched-region filter (`16,354` HG002 v4.2.1 PASS variants inside CMRG genes) |
| `HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz` | GRCh38 / `VCFv4.2` (`chr`-prefixed) | `156,252,944` | H1 real round-trip, H2 (`chr17+chr10`: `317,962` PASS), H3 neg. ctrl & dual throughput |
| `HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed` | GRCh38 / 0-based BED | `11,494,021` | H2 callable coverage rate (`94.26%` for matched-BED HG002 calls) |
| `GRCh38_lowmappabilityall.bed.gz` | GRCh38 v3.5 / 0-based BED | `4,466,466` | H2 `QG5` stratification layer (`LowMap`) |
| `GRCh38_segdups.bed.gz` | GRCh38 v3.5 / 0-based BED | `65,098` | H2 `QG5` stratification layer (`SegDup`) |

### Included demo fixtures (`data/fixtures/`)

- `demo_clinical.vcf` and `demo_regions.bed`: Single-sample fixture containing unnormalized alleles, multi-allelic sites, blind-spot overlaps, and injected `PASS` artifact-suspect calls (triggers exit code `1=FAIL`).
- `demo_multisample.vcf`: Two-sample GRCh38 fixture with multi-allelic `GT:DP:AD:PL:GL` records (`Number=A`, `R`, and `G`).
- `demo_clean_pass.vcf`: Clean single-sample GRCh38 fixture for positive baseline checks.
- `demo_mini_ref.fa`: Minimal FASTA fixture for `.fai`-indexed left-alignment and `REF`-mismatch testing.

---

## 4. Methodology

- **Single-pass streaming validation and hashing (`vcf_io.py`):** `_HashingRawStream` computes exact `SHA-256` and byte length simultaneously while validating `VCFv4.1`–`4.3` headers, coordinate monotonicity, sample-column counts, contig naming style, and deterministic genome-build metadata (`GRCh38` / `GRCh37` / `unknown`).
- **Multi-sample Tan et al. (2015) normalization (`normalize.py`):** Trims avoidable prefix/suffix padding and splits multi-allelic records across every sample column (`cols[9:]`). Remaps `Number=A`, `Number=R`, and VCFv4.2/4.3 `Number=G` (`PL`, `GL`, `GP`) fields for diploid and haploid genotypes; unsupported ploidy or malformed cardinality is safely cleared to `.` with warning counters.
- **Disk-indexed FASTA and `REF` verification (`normalize.py`):** Uncompressed reference FASTAs use `.fai` byte-offset seeking (or auto-scan offsets in `O(C)` memory, safe for Windows `CRLF` and Unix `LF`). Every record's `REF` is verified against the reference before left-alignment under `--ref-mismatch {error,skip,warn}`.
- **Forensic QC gates and Reservoir Sampling (`forensics.py`):** Evaluates `QG1`–`QG5` in one streaming pass. Requires explicit `--sample <NAME>` for multi-sample VCFs. Estimates `DP`/`VAF` quantiles without positional bias using deterministic Vitter Algorithm R Reservoir Sampling (`k=100,000`, `seed=42`). Actively enforces `min_vaf` (`LOW_VAF` flag). Returns **`NOT_ASSESSED`** when `QG4` lacks strand/orientation tags or `QG5` lacks `--bed` layers (`--strict-gates` promotes `QG4=NOT_ASSESSED` to `WARN`, exit `2`).
- **Concordance diffing with build guard (`diff.py`):** Compares naive `CHROM:POS:REF:ALT` keys against canonical normalized biallelic keys. Rejects `GRCh37`-vs-`GRCh38` comparisons by default (`--allow-build-mismatch` opt-in).
- **Exact interval stratification (`bed_io.py`):** Converts 1-based closed VCF spans to 0-based half-open `[start, end)` intervals and queries merged arrays via `bisect_right` while tracking contig-prefix mismatches.

### Memory complexity by command

| Command | Memory profile | Details |
|---|---|---|
| `bva validate` | `O(1)` in record count | Single-pass streaming with incremental `SHA-256` and header build detection. |
| `bva normalize` | `O(1)` in record count (`O(C)` for uncompressed FASTA) | Streams all samples; uses `.fai` byte-offset disk seeking on uncompressed FASTA (`in_memory` fallback for `.fa.gz`). |
| `bva audit` | `O(M_BED + R)` | Single-pass VCF stream + bounded `100,000`-item Reservoir Sampler (`R`) + merged in-memory `BEDIndex` (`M_BED`, ~96 MB for GRCh38 `LowMap` + `SegDup`). |
| `bva diff` | `O(N)` in unique alleles | Stores canonical biallelic allele key sets in memory for exact set intersection. |

---

## 5. Tools & Technologies

- **Core CLI & Validation:** `Python 3.11`–`3.14`, `Typer`, `Rich`, `Pydantic v2`
- **Statistics & Visualization:** `NumPy`, `SciPy` (two-sided Fisher's exact test), `Matplotlib` (300-DPI PNG + pure editable vector SVG with `svg.fonttype="none"`)
- **Quality & Packaging:** `pytest` (54 unit & CLI integration tests), `Ruff` linter, `PEP 621` (`pyproject.toml`), `Conda` (`environment.yml`), `Docker` (`python:3.12-slim`), GitHub Actions matrix CI (Ubuntu + Windows, Python `3.11`–`3.14`)
- **Design choice:** Pure Python with zero C-compiler or `htslib` dependency for frictionless cross-platform installation.

---

## 6. Results

| Benchmark | Dataset scope | Verified result | Negative control / guardrail | Verdict |
|---|---|---|---|---|
| **H1 — Representation-mismatch recovery & real GIAB normalization** | GRCh38 `ClinVar` `chr17+chr10` (`452,460` recs; `152` empty-ALT skipped) + derived stress panels + real `CMRG v1.00` & `HG002 v4.2.1` | ClinVar `chr`-drift Jaccard `0.0000` -> **`1.0000`** (`452,460` recovered); real `CMRG` (`333` unnorm., `1,394` split) & `HG002` (`2,451` unnorm., `3,880` split) **`100.0%` pass-2 idempotent** | **`0/1,000`** false merges on disjoint SNV pairs; **`0/8`** BED boundary errors | **`ROBUST`** |
| **H2 — GIAB blind-spot stratification** | `CMRG v1.00` (`27,939` PASS) vs. matched `HG002` inside `CMRG.bed` (`16,354` PASS) & `HG002 chr17+chr10` (`317,962` PASS) | `CMRG` **`19.56%`** (`LowMap 15.61%`, `SegDup 11.32%`) vs. matched-BED **`7.74%`** (`5.49%` / `5.33%`; `94.26%` callable) vs. `chr17+10` **`7.88%`** (`OR = 2.84`, **`p < 1e-300`**) | `Ti/Tv`: `2.20` (`CMRG`) vs. `2.23` (`HG002`); `QG4 = NOT_ASSESSED` (no strand tags) | **`ROBUST`** |
| **H3 — `PASS` artifact screening calibration** | Seeded binomial-sampled `HG002` neg. ctrl (`1,000` SNVs, `DP 30–150`) + **multi-regime synthetic panel** (`120` spikes: Strong/Moderate/Borderline) | Overall **`97/120 (80.83%)`** — Strong **`100.0%`**, Moderate **`87.5%`**, Borderline **`55.0%`** | Noisy binomial `HG002` FPR **`0/1,000 (0.00%)`** | **`CONTEXT_OR_PROXY_DEPENDENT`** |
| **Streaming throughput (dual sweep)** | Real `HG002 v4.2.1` `.vcf.gz` (`25k` to `500k` variants; wall-clock & `tracemalloc` measured separately) | Raw `stream_vcf()`: **`164,180 var/s`** (`0.74 MB` heap) · Full `audit_vcf()` + `LowMap/SegDup` BEDs: **`26,753 var/s`** (`96.01 MB` heap) | Single-pass `SHA-256` hashing; deterministic `100k` Reservoir Sampling | **Verified** |

- **Reports:** [`results/report.html`](./results/report.html) · [`results/demo_audit/audit_report.html`](./results/demo_audit/audit_report.html)
- **Docs:** [`docs/STUDY_DESIGN.md`](./docs/STUDY_DESIGN.md) · [`docs/ARCHITECTURE.md`](./docs/ARCHITECTURE.md) · [`docs/CLI_REFERENCE.md`](./docs/CLI_REFERENCE.md)

### Figures (`results/figures/`)

![Figure 1: Representation-Mismatch Recovery, Real GIAB Normalization & Specificity Controls](results/figures/fig1_normalization_and_diff_rescue.png)
[Editable vector SVG](results/figures/fig1_normalization_and_diff_rescue.svg)

![Figure 2: GRCh38 GIAB Stratification (Matched CMRG-BED Control) & 4-State Quality Gates](results/figures/fig2_giab_stratification_and_gates.png)
[Editable vector SVG](results/figures/fig2_giab_stratification_and_gates.svg)

![Figure 3: PASS Artifact Screening Calibration — Noisy Binomial Neg. Ctrl vs. Multi-Regime Panel](results/figures/fig3_artifact_forensics_roc_vaf.png)
[Editable vector SVG](results/figures/fig3_artifact_forensics_roc_vaf.svg)

![Figure 4: stream_vcf() vs. Full audit_vcf() Performance & Integrated Forensic Summary](results/figures/fig4_cli_throughput_and_architecture.png)
[Editable vector SVG](results/figures/fig4_cli_throughput_and_architecture.svg)

---

## 7. Limitations

Understanding the boundary between computational data screening and scientific or clinical inference is essential when interpreting `bva` outputs:

- **Screening flags are not diagnostic conclusions:** Flags such as `FFPE_SUSPECT`, `OXOG_SUSPECT`, `STRAND_BIAS`, or `BLINDSPOT:LowMap` indicate statistical risk patterns inside sequencing reads or genomic intervals. They do **not** prove a variant is an artifact, nor do they establish pathogenicity or benignity. Clinical and high-stakes research decisions require orthogonal confirmation (matched-normal sequencing, long-read phasing, Sanger sequencing, or ddPCR).
- **H3 calibration panel is not a clinical FFPE cohort (`CONTEXT_OR_PROXY_DEPENDENT`):** Even after adding finite-depth binomial read-count variance and borderline skew/depth regimes, H3 relies on synthetic spike-ins rather than real tumor FFPE samples with orthogonal ground truth. It calibrates detector mechanics and edge-case sensitivity drop-off (`100.0%` Strong -> `55.0%` Borderline), not real-world clinical PPV or NPV.
- **H2 ascertainment and gene-selection context:** `CMRG v1.00` intentionally curates 273 medically relevant genes known to be difficult to map or resolve with short reads. Comparing `CMRG` (`19.56%`) against `HG002 v4.2.1` inside the same `CMRG.bed` (`7.74%`) shows that standard `v4.2.1` benchmark regions miss the harder `LowMap`/`SegDup` loci in those genes; it does not imply every medical gene carries a ~20% blind-spot rate.
- **Default normalization mode is `trimmed_only`:** Without `--fasta`, `bva normalize` trims avoidable padding and splits multi-allelic sites (remapping `Number=A`/`R`/`G`) but does not left-align indels across tandem repeats. Pass `--fasta <ref.fa>` to activate `left_aligned_fasta` mode with `REF` verification.
- **Contig canonicalization is not genome-build liftover:** Harmonizing `chr17` and `17` never converts coordinates between `GRCh37` and `GRCh38`. `bva diff` rejects cross-build comparisons unless `--allow-build-mismatch` is explicitly passed.
- **External binary parity and memory bounds:** Because `bcftools` is not installed on the Windows development host, multi-allelic and `Number=G` parity are tested via VCFv4.2/4.3 specification golden vectors and Tan et al. (2015) cases in `pytest`. `bva diff` holds unique allele keys in memory (`O(N)` RAM), and `bva audit` holds merged BED intervals in memory (~96 MB for GRCh38 `LowMap` + `SegDup`).
- **Beta status:** The package is classified as `Development Status :: 4 - Beta` and should be treated as a research-use-only tool pending external validation on independent clinical cohorts.

---

## 8. Reproducibility

- **Pinned environments:** Exact tested dependency versions live in [`requirements.txt`](./requirements.txt), Conda setup in [`environment.yml`](./environment.yml), PEP 621 metadata in [`pyproject.toml`](./pyproject.toml), and containerized execution in [`Dockerfile`](./Dockerfile).
- **Cryptographic data & artifact lock:** Raw benchmark datasets are verified by exact byte length and `SHA-256` in `data/raw/download_manifest.json`. Tracked code outputs, figures, CSVs, and docs are locked by `benchmarks/reconcile_numbers.py` and verified automatically in GitHub Actions via `python benchmarks/reconcile_numbers.py --verify-lock`.
- **Deterministic seeds:** Reservoir sampling (`seed=42`) and H3 binomial negative-control simulation (`np.random.default_rng(42)`) are fully deterministic.
- **Automated testing:** `54/54` `pytest` tests and `ruff check` run on Ubuntu and Windows across Python `3.11`–`3.14` in [`.github/workflows/ci.yml`](./.github/workflows/ci.yml).

### Repository structure

```text
bio-variant-auditor-cli/
├── .github/workflows/ci.yml        # Matrix CI: Ubuntu + Windows (Python 3.11–3.14) + SHA-256 lock
├── benchmarks/                     # SHA-256 fetcher, GRCh38 benchmark, perturbations & reconcile lock
├── data/fixtures/                  # Demo VCFs (clinical, clean, multi-sample), BED & mini FASTA
├── docs/                           # STUDY_DESIGN.md, ARCHITECTURE.md, CLI_REFERENCE.md
├── results/                        # Benchmark report, demo_audit/ sample, CSVs, 4 PNG+SVG figs
├── src/bio_variant_auditor/        # Installable PEP 621 package (bva CLI)
├── tests/                          # 54 deterministic pytest unit & CLI integration tests
├── Dockerfile                      # Reproducible python:3.12-slim container image
├── environment.yml                 # Conda environment specification
├── pyproject.toml                  # PEP 621 metadata (Beta), bva scripts, pytest & ruff config
├── requirements.txt                # Exact == pinned dependencies
└── README.md
```

---

## 9. How to Run

```bash
# 1. Install editable package with dev dependencies
pip install -e ".[dev]"

# 2. Verify installation, lint, 54 tests & SHA-256 lock
bva --version
ruff check src tests benchmarks
pytest -v --tb=short
python benchmarks/reconcile_numbers.py --verify-lock

# 3. Audit the single-sample demo fixture (exits 1=FAIL due to injected artifacts + blind spots)
bva audit data/fixtures/demo_clinical.vcf \
  --bed LowMap=data/fixtures/demo_regions.bed \
  --out-dir results/demo_audit

# 4. Normalize & audit the multi-sample fixture (remaps GT, AD, PL, GL across all samples)
bva normalize data/fixtures/demo_multisample.vcf -o /tmp/ms_norm.vcf --json
bva audit data/fixtures/demo_multisample.vcf --sample SAMPLE_B --json

# 5. Enforce strict artifact evidence checking on sites-only VCFs
bva audit sites_only.vcf --strict-gates

# 6. Reproduce the full GRCh38 benchmark suite (fetches/verifies public inputs)
python benchmarks/run_portfolio_benchmark.py
python benchmarks/run_hypothesis_perturbations.py
```

```bash
# Optional: run inside Docker
docker build -t bio-variant-auditor .
docker run --rm -v "$PWD:/work" -w /work bio-variant-auditor \
  validate data/fixtures/demo_clinical.vcf --json
```

> On Windows without `Scripts\` on `PATH`, replace `bva` with `python -m bio_variant_auditor`.
