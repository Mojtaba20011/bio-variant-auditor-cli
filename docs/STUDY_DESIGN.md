# Study Design & Benchmark Specification — `bio-variant-auditor-cli`

## 1. Benchmark Objective

Quantify the real-world diagnostic value, specificity, and streaming performance of `bio-variant-auditor-cli` (`bva` v1.0.0) across three pre-interpretation VCF failure modes that routinely pass `FILTER=PASS` with `exit code 0`:

1. **Representation & Contig-Drift False Negatives (`H1`)**
2. **GRCh38 `LowMap` / `SegDup` Blind-Spot Enrichment (`H2`)**
3. **`PASS` Artifact Screening: Strand Bias, `FFPE`, and `8-oxoG` (`H3`)**

## 2. Primary Data Provenance (SHA-256 Locked)

All 6 public GRCh38 benchmark inputs are verified via `benchmarks/fetch_benchmark_data.py` and recorded in `data/raw/download_manifest.json`:

| File | Build / Format | Size (Bytes) | Role |
|---|---|---:|---|
| `clinvar.vcf.gz` | GRCh38 / `VCFv4.1` (bare contigs `1..22,X,Y`) | `202,509,693` | H1 (`chr17` + `chr10` clinical slice: `452,460` non-empty-ALT records; `152` empty-ALT records skipped) |
| `HG002_GRCh38_CMRG_smallvar_v1.00.vcf.gz` | GRCh38 / `VCFv4.2` (`chr`-prefixed) | `231,237` | H2 (full 273 medically relevant challenging genes: `27,939` PASS variants) |
| `HG002_GRCh38_CMRG_smallvar_v1.00.bed` | GRCh38 / 0-based BED | `61,538` | CMRG reference scope metadata |
| `HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz` | GRCh38 / `VCFv4.2` (`chr`-prefixed) | `156,252,944` | H2 (`chr17` + `chr10`: `317,962` PASS variants), H3 clean negative control (`1,000` real SNVs), & throughput sweep (`25k–500k` variants) |
| `GRCh38_lowmappabilityall.bed.gz` | GRCh38 v3.5 / 0-based BED | `4,466,466` | H2 `QG5` stratification layer (`LowMap`) |
| `GRCh38_segdups.bed.gz` | GRCh38 v3.5 / 0-based BED | `65,098` | H2 `QG5` stratification layer (`SegDup`) |

## 3. Falsifiable Claim–Baseline Triplets (`H1–H3`)

| ID | Claim | Baseline | Falsification Criterion | Observed Result | Verdict |
|---|---|---|---|---|---|
| **H1** | Canonical contig normalization + Tan et al. (2015) parsimonious trimming + multi-allelic decomposition recovers equivalent alleles missed by naive `CHROM:POS:REF:ALT` matching without introducing false merges. | Naive exact string matching on real ClinVar `chr17+chr10` (`452,460` recs; bare vs. `chr`-prefixed, padded `unnormalized` stress test `n=500`, co-located `multiallelic` bundle `n=39,773` sites / `85,898` alleles). | Rescue rate `< 100%`, any false merge (`> 0`) on disjoint negative-control pairs (`n=1,000`), or any BED boundary error (`> 0`). | Rescued `452,460/452,460` (`100.00%`); naive Jaccard `0.0000` → normalized `1.0000`; negative-control false merges `0/1,000`; BED boundary errors `0/8`. | **`ROBUST`** |
| **H2** | On real GRCh38 GIAB truth sets, challenging medically relevant genes (`CMRG v1.00`) carry significantly higher `QG5` (`LowMap`/`SegDup`) blind-spot burden than the broader `HG002 v4.2.1` `chr17+chr10` benchmark while maintaining comparable `Ti/Tv` stability. | Full `CMRG v1.00` (`27,939` PASS) vs. `HG002 v4.2.1 chr17+chr10` (`317,962` PASS) under identical `bva audit` thresholds. | Odds ratio `< 2.0` or Fisher exact `p >= 1e-100`. | `CMRG` `19.56%` (`5,464/27,939`) vs. `HG002` `7.88%` (`25,055/317,962`); Fisher **`OR = 2.8421`**, **`p < 1e-300`**. `Ti/Tv`: `2.20` (`CMRG`) vs. `2.23` (`HG002`). | **`ROBUST`** |
| **H3** | Combining exact Fisher strand-bias testing with low-VAF `F1R2`/`F2R1` orientation screening detects injected `FILTER=PASS` `FFPE`/`8-oxoG`/strand-bias artifacts while keeping false positives `< 1%` on clean real `HG002` negative-control SNVs. | `1,000` real `HG002` `chr17` `PASS` SNVs (balanced `DP=100` read counts attached as negative control) vs. `60` synthetic `FILTER=PASS` calibration spike-ins (`20` FFPE, `20` 8-oxoG, `20` strand-bias). | Recall `< 95%` or clean negative-control FPR `>= 1%`. | Recall **`60/60 (100.00%)`** (`20` FFPE, `20` 8-oxoG, `33` strand-bias flags incl. overlaps); clean FPR **`0/1,000 (0.00%)`**. | **`ROBUST`** |

## 4. Scope Boundaries, Negative Controls & Limitations

- **Default normalization mode is `trimmed_only`:** Without `--fasta`, `bva normalize` trims avoidable prefix/suffix padding and decomposes multi-allelic records, but does **not** perform repeat-aware left-alignment. Supply `--fasta` to activate `left_aligned_fasta` mode.
- **H3 is a Controlled Sensitivity Calibration Panel, NOT a clinical FFPE cohort:** Public GIAB truth VCFs (`HG002`) do not ship somatic tumor `F1R2`/`F2R1` artifact read counts. The `60` injected `FILTER=PASS` records calibrate detector recall under known ground truth and must not be interpreted as real-world clinical PPV/sensitivity.
- **H1 ClinVar naturally pre-normalized baseline:** In the current `clinvar.vcf.gz` `chr17+chr10` slice (`452,460` records, `152` empty-ALT skipped), NCBI ClinVar already provides `0` naturally unnormalized and `0` naturally multi-allelic records. Therefore, the `unnormalized` (`n=500`) and `multiallelic` (`n=39,773` sites / `85,898` alleles) sub-panels represent **ClinVar-derived representation stress tests**, whereas `chr_drift` reflects the genuine real-world mismatch between ClinVar bare contigs (`17`/`10`) and GIAB `chr`-prefixed contigs (`chr17`/`chr10`).
- **Throughput measurement scope:** Peak throughput (`56,949 var/s` across `25k–500k` real `HG002 v4.2.1` records) and peak Python heap (`0.719 MB`) measure actual **`bio_variant_auditor.vcf_io.stream_vcf()`** gzipped VCF streaming via `tracemalloc` (excluding OS C-library page buffers).
