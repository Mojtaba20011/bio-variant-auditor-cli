# Study Design & Benchmark Specification — `bio-variant-auditor-cli` (`v1.1.0`)

## 1. Benchmark Objective

Evaluate `bio-variant-auditor-cli` (`bva` v1.1.0, Beta / Research Use Only) across three pre-interpretation VCF failure modes:

1. **Representation-Mismatch Recovery & Real GIAB Normalization (`H1`)**
2. **GRCh38 `LowMap` / `SegDup` Blind-Spot Stratification with Matched-BED Control (`H2`)**
3. **`PASS` Artifact Screening Calibration under Noisy Binomial Sampling (`H3`)**

## 2. Primary Data Provenance (SHA-256 Locked)

All 7 public GRCh38 inputs are verified via `benchmarks/fetch_benchmark_data.py` and recorded in `data/raw/download_manifest.json`:

| File | Build / Format | Size (Bytes) | Role |
|---|---|---:|---|
| `clinvar.vcf.gz` | GRCh38 / `VCFv4.1` (bare contigs `1..22,X,Y`) | `202,509,693` | H1 (`chr17` + `chr10`: `452,460` non-empty-ALT records; `152` empty-ALT skipped) |
| `HG002_GRCh38_CMRG_smallvar_v1.00.vcf.gz` | GRCh38 / `VCFv4.2` (`chr`-prefixed) | `231,237` | H1 real round-trip & H2 (273 challenging genes: `27,939` PASS) |
| `HG002_GRCh38_CMRG_smallvar_v1.00.bed` | GRCh38 / 0-based BED | `61,538` | H2 matched-region filter (`16,354` HG002 v4.2.1 PASS variants inside CMRG genes) |
| `HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz` | GRCh38 / `VCFv4.2` (`chr`-prefixed) | `156,252,944` | H1 real round-trip, H2 (`chr17+chr10`: `317,962` PASS), H3 neg. ctrl & dual throughput sweep |
| `HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed` | GRCh38 / 0-based BED | `11,494,021` | H2 callable coverage rate (`94.26%` for matched-BED HG002 calls) |
| `GRCh38_lowmappabilityall.bed.gz` | GRCh38 v3.5 / 0-based BED | `4,466,466` | H2 `QG5` stratification layer (`LowMap`) |
| `GRCh38_segdups.bed.gz` | GRCh38 v3.5 / 0-based BED | `65,098` | H2 `QG5` stratification layer (`SegDup`) |

## 3. Falsifiable Claim–Baseline Triplets (`H1–H3`)

| ID | Claim | Baseline | Observed Result | Verdict |
|---|---|---|---|---|
| **H1** | Contig canonicalization + Tan et al. (2015) trimming + multi-allelic splitting recovers representation mismatches with `0` false merges and achieves `100%` pass-2 idempotency on real GIAB VCFs. | Naive exact matching on ClinVar `chr17+chr10` (`452,460` recs; bare vs. `chr`-prefixed, padded stress panel `n=500`, co-located multi-allelic panel `n=39,773` sites) + real `CMRG`/`HG002` round-trip. | ClinVar `chr`-drift Jaccard `0.0000` → **`1.0000`** (`452,460` recovered); real `CMRG` (`333` unnorm., `1,394` split) & `HG002` (`2,451` unnorm., `3,880` split) **`100.0%` pass-2 idempotent**; `0/1,000` false merges; `0/8` BED boundary errors. | **`ROBUST`** |
| **H2** | On real GRCh38 GIAB truth sets, challenging medically relevant genes (`CMRG v1.00`) carry substantially higher `LowMap`/`SegDup` blind-spot burden than `HG002 v4.2.1` (`chr17+chr10` and matched `CMRG.bed`). | `CMRG v1.00` (`27,939` PASS) vs. matched-region `HG002` inside `CMRG.bed` (`16,354` PASS) and `HG002 chr17+chr10` (`317,962` PASS). | `CMRG` **`19.56%`** (`LowMap 15.61%`, `SegDup 11.32%`) vs. matched-BED **`7.74%`** (`LowMap 5.49%`, `SegDup 5.33%`; `94.26%` callable) vs. `chr17+10` **`7.88%`** (`OR = 2.84`, **`p < 1e-300`**). `QG4 = NOT_ASSESSED`. | **`ROBUST`** |
| **H3** | Combining exact Fisher strand-bias testing with low-VAF `F1R2`/`F2R1` orientation screening detects injected `FILTER=PASS` `FFPE`/`8-oxoG`/strand-bias artifacts under noisy finite-depth negative controls. | `1,000` real `HG002 chr17` SNVs with seeded binomial read counts (`DP 30–150`) vs. `120` multi-regime synthetic `PASS` spikes (`40` Strong, `40` Moderate, `40` Borderline). | Overall **`97/120 (80.83%)`** (Strong **`100.0%`**, Moderate **`87.5%`**, Borderline **`55.0%`**); noisy `HG002` FPR **`0/1,000 (0.00%)`**. | **`CONTEXT_OR_PROXY_DEPENDENT`** |

## 4. Scope Boundaries & Limitations

- **Default normalization mode is `trimmed_only`:** Without `--fasta`, `bva normalize` trims avoidable prefix/suffix padding and decomposes multi-allelic records across all samples (remapping `Number=A`/`R`/`G`), but does not left-align indels across tandem repeats unless `--fasta` is provided.
- **H3 is NOT a clinical FFPE tumor cohort:** It is a controlled sensitivity/specificity calibration stress panel using synthetic spike-ins and binomial-sampled negative controls.
- **H2 ascertainment note:** Inside the exact same 273 genes (`CMRG.bed`), `HG002 v4.2.1` emits `16,354` calls (`7.74%` blind-spot) vs. `27,939` calls (`19.56%` blind-spot) in `CMRG v1.00`, demonstrating that `CMRG` specifically resolves harder `LowMap`/`SegDup` loci missing from standard `v4.2.1` regions.
- **Dual throughput measurement:** Wall-clock speed is measured **without** `tracemalloc` instrumentation (`stream_vcf()` peak **`164,180 var/s`**, `0.74 MB`; full single-pass `audit_vcf()` with `LowMap+SegDup` BEDs peak **`26,753 var/s`**, `96.01 MB`).
- **Research Use Only:** `bva` does not perform clinical variant interpretation or genome-build liftover.
