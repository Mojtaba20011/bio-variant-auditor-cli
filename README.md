# `bio-variant-auditor-cli` (`bva`)

![Status](https://img.shields.io/badge/Status-Complete%20%26%20Self--Audited-009E73)
![Python](https://img.shields.io/badge/Python-3.11%E2%80%933.14-0072B2)
![CLI](https://img.shields.io/badge/CLI-Typer%20%7C%20Rich%20%7C%20Pydantic%20v2-805AD5)
![Tests](https://img.shields.io/badge/pytest-43%2F43%20Passing-2F855A)
![Lint](https://img.shields.io/badge/ruff-0%20Errors-2F855A)
![License](https://img.shields.io/badge/License-MIT-lightgrey)

`bva` is a constant-memory (`O(1)`-RAM) Python CLI built with `Typer`, `Rich`, and `Pydantic v2` for pre-interpretation clinical and somatic VCF QC. It handles Tan et al. (2015) parsimonious allele normalization, exact `0-based`/`1-based` BED stratification, and concordance diffing. It runs on Windows, Linux, and macOS with no C compiler or `htslib` dependency and returns deterministic CI exit codes (`0=PASS`, `2=WARN`, `1=FAIL`).

> **Interactive Report:** [View Live HTML Report (GitHub Pages)](https://mojtaba20011.github.io/bio-variant-auditor-cli/) · Local file: [`results/report.html`](./results/report.html)

---

## Verified benchmark metrics

| Benchmark | Dataset scope | Verified result | Negative control / guardrail | Verdict |
|---|---|---|---|---|
| **H1 — Normalization & diff rescue** | Real GRCh38 `ClinVar` `chr17+chr10` (`452,460` non-empty-ALT recs; `152` empty-ALT skipped) | Naive Jaccard `0.0000` → Normalized **`1.0000`** (`452,460` FN rescued across `chr`-drift; `500` padded & `39,773` multi-allelic stress bundles also `100%` rescued) | **`0/1,000`** false merges on disjoint SNV pairs; **`0/8`** BED boundary errors | **`ROBUST`** |
| **H2 — GIAB blind-spot stratification** | Real `CMRG v1.00` (`27,939` PASS) vs. `HG002 v4.2.1 chr17+chr10` (`317,962` PASS) | `CMRG` **`19.56%`** (`5,464/27,939`) vs. `HG002` **`7.88%`** (`25,055/317,962`), Fisher **`OR = 2.84`**, **`p < 1e-300`** | `Ti/Tv`: `2.20` (`CMRG`) vs. `2.23` (`HG002`); `CMRG` multi-allelic `4.99%` (`1,394/27,939`) | **`ROBUST`** |
| **H3 — `PASS` artifact calibration** | Real clean `HG002` `chr17` (`1,000` SNVs w/ attached balanced `DP=100` counts) + **Controlled Sensitivity Calibration Panel** (`60` synthetic `PASS` artifacts) | Recall **`60/60 (100.00%)`** (`20` FFPE, `20` 8-oxoG, `33` strand-bias flags incl. overlaps) | Clean zero-noise `HG002` FPR **`0/1,000 (0.00%)`** | **`ROBUST`** |
| **Streaming throughput** | Real `bva.vcf_io.stream_vcf()` on `HG002 v4.2.1` `.vcf.gz` (`25k` to `500k` variants) | Peak **`56,949 var/s`** (flat `54.8k–56.9k var/s`) | Constant **`0.719 MB`** peak Python heap (`tracemalloc`) | **`O(1) RAM`** |

- **Standalone report:** [`results/report.html`](./results/report.html)
- **Docs:** [`docs/STUDY_DESIGN.md`](./docs/STUDY_DESIGN.md) | [`docs/ARCHITECTURE.md`](./docs/ARCHITECTURE.md) | [`docs/CLI_REFERENCE.md`](./docs/CLI_REFERENCE.md)

---

## Figures (`results/figures/`)

Figures are rendered at 300-DPI PNG and raw editable vector SVG (`svg.fonttype = "none"`):

![Figure 1: Tan et al. Normalization, Contig-Drift Rescue & Exact BED Boundary Audit](results/figures/fig1_normalization_and_diff_rescue.png)
[Editable vector SVG](results/figures/fig1_normalization_and_diff_rescue.svg)

![Figure 2: Real GRCh38 GIAB Stratification & Automated QG1–QG5 Gate Evaluation](results/figures/fig2_giab_stratification_and_gates.png)
[Editable vector SVG](results/figures/fig2_giab_stratification_and_gates.svg)

![Figure 3: PASS Artifact Forensics — Clean HG002 Negative Control vs. Controlled Calibration Panel](results/figures/fig3_artifact_forensics_roc_vaf.png)
[Editable vector SVG](results/figures/fig3_artifact_forensics_roc_vaf.svg)

![Figure 4: Constant-Memory O(1)-RAM Streaming Performance & Integrated Triage Summary](results/figures/fig4_cli_throughput_and_architecture.png)
[Editable vector SVG](results/figures/fig4_cli_throughput_and_architecture.svg)

---

## Pitfalls caught

1. **Contig-prefix drift (`chr17` vs. `17`).** `clinvar.vcf.gz` ships `VCFv4.1` with bare contigs (`17`, `10`), while `GIAB HG002` ships `VCFv4.2` with `chr`-prefixed contigs (`chr17`, `chr10`). Naive string matching returns `0.00%` overlap with exit code `0`. `bva diff` and `bva audit` canonicalize contigs and report `contig_prefix_mismatches`.
2. **ClinVar empty-`ALT` records (`ALT=.`).** The `chr17+chr10` ClinVar slice contains `152` records with `ALT == "."` alongside `452,460` variant records. Strict parsing avoids index crashes and tracks skipped rows.
3. **Higher blind-spot burden in CMRG genes.** `CMRG v1.00` (273 medically relevant genes) shows `19.56%` `LowMap`/`SegDup` blind-spot overlap versus `7.88%` in `HG002 v4.2.1 chr17+chr10` (`OR = 2.84`, `p < 1e-300`), triggering `QG5 = WARN` (and `QG2 = WARN` because `333/27,939` [`1.19% > 1.00%`] alleles are unnormalized vs. `0.77%` in `HG002`, while `Ti/Tv = 2.20`).
4. **Disjoint negative-control collision.** An initial H1 negative-control draft mutated `A>G` to `A>T` at real ClinVar loci and hit `54` false merges from real multi-allelic ClinVar records at the same `(chrom, pos, ref)`. Restricting negative controls to absent alleles verified `0/1,000` false merges.
5. **`FILTER=PASS` artifacts (`FFPE`, `8-oxoG`, strand bias).** Low-VAF `C>T`/`G>A` (`FFPE`) and `G>T`/`C>A` (`8-oxoG`) substitutions with skewed `F1R2`/`F2R1` orientation (or strand asymmetry when orientation tags are absent) are flagged even when `FILTER == "PASS"`, returning exit code `2` (`WARN`) or `1` (`FAIL`).

---

## Quick start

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

## Limitations

- **Default normalization mode is `trimmed_only`.** Without `--fasta`, `bva normalize` trims avoidable padding and splits multi-allelic sites (`Number=A`/`R` remapped) but does not left-align indels across tandem repeats. Pass `--fasta <ref.fa>` for `left_aligned_fasta` mode.
- **H3 calibration panel.** Public GIAB truth VCFs omit somatic tumor `F1R2`/`F2R1` counts, so H3 pairs real clean `HG002` calls (negative control) with a **Controlled Sensitivity Calibration Panel** of `60` synthetic `FILTER=PASS` artifacts. It is not a clinical FFPE tumor cohort.
- **Single-sample pure-Python design.** `bva validate`, `audit`, and `normalize` run in constant `O(1)` RAM in pure Python (no `htslib`/`.tbi` required). `bva diff` holds allele key sets in memory (`O(N)` RAM). Current `FORMAT` parsing reads the primary sample column (`cols[9]`).

---

## Repository structure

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
