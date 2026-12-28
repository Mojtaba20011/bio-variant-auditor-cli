# `bio-variant-auditor-cli` (`bva`)

![Status](https://img.shields.io/badge/Status-Complete%20%26%20Self--Audited-009E73)
![Python](https://img.shields.io/badge/Python-3.11%E2%80%933.14-0072B2)
![CLI](https://img.shields.io/badge/CLI-Typer%20%7C%20Rich%20%7C%20Pydantic%20v2-805AD5)
![Tests](https://img.shields.io/badge/pytest-43%2F43%20Passing-2F855A)
![Lint](https://img.shields.io/badge/ruff-0%20Errors-2F855A)
![License](https://img.shields.io/badge/License-MIT-lightgrey)

An installable, constant-memory (`O(1)`-RAM) **Typer + Rich + Pydantic v2** Python CLI toolkit for **pre-interpretation clinical & somatic VCF forensics**, **Tan et al. (2015) parsimonious allele normalization**, **exact `0-based`/`1-based` BED stratification**, and **concordance diffing** — engineered for zero-friction cross-platform installation (Windows, Linux, macOS; zero C-compiler / `htslib` dependencies) and deterministic CI exit codes (`0=PASS`, `2=WARN`, `1=FAIL`).

---

## Key Verified Benchmark Metrics

| Benchmark | Dataset Scope | Verified Result | Negative Control / Guardrail | Verdict |
|---|---|---|---|---|
| **H1 — Normalization & Diff Rescue** | Real GRCh38 `ClinVar` `chr17+chr10` (`452,460` non-empty-ALT recs; `152` empty-ALT skipped) | Naive Jaccard `0.0000` → Normalized **`1.0000`** (`452,460` FN rescued across `chr`-drift; `500` padded & `39,773` multi-allelic stress bundles also `100%` rescued) | **`0/1,000`** false merges on disjoint SNV pairs; **`0/8`** BED boundary errors | **`ROBUST`** |
| **H2 — GIAB Blind-Spot Stratification** | Real `CMRG v1.00` (`27,939` PASS) vs. `HG002 v4.2.1 chr17+chr10` (`317,962` PASS) | `CMRG` **`19.56%`** (`5,464/27,939`) vs. `HG002` **`7.88%`** (`25,055/317,962`) — Fisher **`OR = 2.84`**, **`p < 1e-300`** | `Ti/Tv`: `2.20` (`CMRG`) vs. `2.23` (`HG002`); `CMRG` multi-allelic `4.99%` (`1,394/27,939`) | **`ROBUST`** |
| **H3 — `PASS` Artifact Calibration** | Real clean `HG002` `chr17` (`1,000` SNVs w/ attached balanced `DP=100` counts) + **Controlled Sensitivity Calibration Panel** (`60` synthetic `PASS` artifacts) | Recall **`60/60 (100.00%)`** (`20` FFPE, `20` 8-oxoG, `33` strand-bias flags incl. overlaps) | Clean zero-noise `HG002` FPR **`0/1,000 (0.00%)`** | **`ROBUST`** |
| **Streaming Throughput** | Real `bva.vcf_io.stream_vcf()` on `HG002 v4.2.1` `.vcf.gz` (`25k` to `500k` variants) | Peak **`56,949 var/s`** (flat `54.8k–56.9k var/s`) | Constant **`0.719 MB`** peak Python heap (`tracemalloc`) | **`O(1) RAM`** |

- **Standalone Audited Report:** [`results/report.html`](./results/report.html)
- **Engineering & Audit Docs:** [`docs/STUDY_DESIGN.md`](./docs/STUDY_DESIGN.md) | [`docs/ARCHITECTURE.md`](./docs/ARCHITECTURE.md) | [`docs/CLI_REFERENCE.md`](./docs/CLI_REFERENCE.md)

---

## Key Generated Figures (`results/figures/`)

All figures are rendered at **300 DPI PNG + pure editable vector SVG** (`svg.fonttype = "none"`):

![Figure 1: Tan et al. Normalization, Contig-Drift Rescue & Exact BED Boundary Audit](results/figures/fig1_normalization_and_diff_rescue.png)
📄 **[Editable Vector SVG](results/figures/fig1_normalization_and_diff_rescue.svg)**

![Figure 2: Real GRCh38 GIAB Stratification & Automated QG1–QG5 Gate Evaluation](results/figures/fig2_giab_stratification_and_gates.png)
📄 **[Editable Vector SVG](results/figures/fig2_giab_stratification_and_gates.svg)**

![Figure 3: PASS Artifact Forensics — Clean HG002 Negative Control vs. Controlled Calibration Panel](results/figures/fig3_artifact_forensics_roc_vaf.png)
📄 **[Editable Vector SVG](results/figures/fig3_artifact_forensics_roc_vaf.svg)**

![Figure 4: Constant-Memory O(1)-RAM Streaming Performance & Integrated Triage Summary](results/figures/fig4_cli_throughput_and_architecture.png)
📄 **[Editable Vector SVG](results/figures/fig4_cli_throughput_and_architecture.svg)**

---

## The "10% Biological & Engineering Insight" — Silent Pitfalls Caught

1. **Contig-Prefix Drift (`chr17` vs. `17`) Destroys Naive Concordance:** Real `clinvar.vcf.gz` ships **`VCFv4.1`** with **bare contigs (`17`, `10`)**, whereas `GIAB HG002` ships **`VCFv4.2`** with **`chr`-prefixed contigs (`chr17`, `chr10`)**. Naive string matching silently yields **`0.00%` overlap** with exit code `0`. `bva diff` and `bva audit` canonicalize contigs while explicitly counting `contig_prefix_mismatches`.
2. **Real ClinVar Empty-`ALT` Records (`ALT=.`):** The `chr17+chr10` ClinVar slice contains **`152`** records with `ALT == "."` alongside **`452,460`** variant records. Strict parsing prevents index crashes and tracks skipped rows transparently.
3. **Challenging Medical Genes Carry Nearly 3× Blind-Spot Odds:** Across real GRCh38 truth sets, `CMRG v1.00` (273 challenging medically relevant genes) shows **`19.56%`** `LowMap`/`SegDup` blind-spot overlap vs. **`7.88%`** in `HG002 v4.2.1 chr17+chr10` (**`OR = 2.84`, `p < 1e-300`**), automatically triggering `QG5 = WARN` (and `CMRG` triggers `QG2 = WARN` due to **`333/27,939` (`1.19% > 1.00%`)** unnormalized alleles vs. `0.77%` in `HG002`, while retaining clean `Ti/Tv = 2.20`).
4. **Disjoint Negative-Control Collision Caught During Benchmarking:** Our first H1 negative-control draft mutated `A>G` to `A>T` at real ClinVar loci—and immediately caught **`54` false merges** caused by *real* multi-allelic co-located ClinVar records at the exact same `(chrom, pos, ref)`. Restricting negative controls to truly absent alleles verified **`0/1,000`** false merges.
5. **Silent `FILTER=PASS` Artifacts (`FFPE`, `8-oxoG`, Strand Bias):** Low-VAF `C>T`/`G>A` (`FFPE`) and `G>T`/`C>A` (`8-oxoG`) substitutions with skewed `F1R2`/`F2R1` orientation (or strand-asymmetry proxy when orientation tags are absent) are flagged even when `FILTER == "PASS"`, returning CI exit code `2` (`WARN`) or `1` (`FAIL`).

---

## Quick Start

```bash
# Install editable package with dev dependencies
pip install -e ".[dev]"

# Verify installation & run 43 unit/CLI integration tests
bva --version
pytest -v --tb=short
ruff check src tests benchmarks

# Validate & audit the included zero-download demo fixture
bva validate data/fixtures/demo_clinical.vcf
bva audit data/fixtures/demo_clinical.vcf \
  --bed LowMap=data/fixtures/demo_regions.bed \
  --out-dir results/demo_audit

# Normalize alleles (Tan et al. 2015) and diff against raw VCF
bva normalize data/fixtures/demo_clinical.vcf -o /tmp/demo_norm.vcf
bva diff data/fixtures/demo_clinical.vcf /tmp/demo_norm.vcf
```

> On Windows without `Scripts\` on `PATH`, replace `bva` with `python -m bio_variant_auditor`.

---

## Limitations & Scope Honesty

- **Default normalization mode is `trimmed_only`:** Without `--fasta`, `bva normalize` trims avoidable padding and splits multi-allelic sites (`Number=A`/`R` remapped) but does not left-align indels across tandem repeats. Pass `--fasta <ref.fa>` to enable `left_aligned_fasta` mode.
- **H3 Calibration Panel:** Because public GIAB truth VCFs omit somatic tumor `F1R2`/`F2R1` counts, H3 pairs real clean `HG002` calls (negative control) with a **Controlled Sensitivity Calibration Panel** of `60` synthetic `FILTER=PASS` artifacts. It is **not** a clinical FFPE tumor cohort.
- **Single-sample & pure-Python trade-off:** `bva validate`, `audit`, and `normalize` run in constant `O(1)` RAM in pure Python (no `htslib`/`.tbi` index required). `bva diff` materializes allele key sets in memory (`O(N)` RAM). Current `FORMAT` parsing targets the primary sample column (`cols[9]`).

---

## Repository Structure

```text
bio-variant-auditor-cli/
├── .github/workflows/ci.yml        # Matrix CI: Ubuntu + Windows (Python 3.11–3.14)
├── benchmarks/                     # SHA-256 fetcher, GRCh38 benchmark & reconcile lock
├── data/fixtures/                  # Tiny tracked demo VCF, BED & mini FASTA
├── docs/                           # STUDY_DESIGN.md, ARCHITECTURE.md, CLI_REFERENCE.md
├── results/                        # Audited HTML report, CSVs, 4 PNG+SVG figs, audits/
├── src/bio_variant_auditor/        # Installable PEP 621 package (bva CLI)
├── tests/                          # 43 deterministic pytest unit & CLI tests
├── environment.yml                 # Conda environment specification (Python 3.14)
├── pyproject.toml                  # PEP 621 metadata, bva scripts, pytest & ruff config
├── requirements.txt                # Exact == pinned dependencies
└── README.md
```
