# Stage 01 — Metadata & Input Forensics Report (`bio-variant-auditor-cli`)

## Phase 0 — Dataset Ontology & Anti-Tunnel-Vision Gate

1. **Outcome & design shape:** Software-tool forensic benchmark validating `bva` v1.0.0 across three pre-interpretation VCF failure modes: representation/contig-drift rescue (`H1`), GRCh38 blind-spot stratification (`H2`), and `PASS` artifact screening calibration (`H3`).
2. **Primary files, join keys & reference versions:** 6 SHA-256-locked GRCh38 files (`clinvar.vcf.gz` `VCFv4.1`, `HG002_GRCh38_CMRG_smallvar_v1.00.vcf.gz` `VCFv4.2`, `HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz` `VCFv4.2`, `HG002_GRCh38_CMRG_smallvar_v1.00.bed`, `GRCh38_lowmappabilityall.bed.gz`, `GRCh38_segdups.bed.gz`) plus 3 tracked demo fixtures (`demo_clinical.vcf`, `demo_regions.bed`, `demo_mini_ref.fa`). Join keys: canonicalized `(chrom, pos, ref, alt)` and exact 0-based half-open `[start, end)` BED spans.
3. **Unit of independence (`N`) vs. record count (`n`):** `N = 1` reference genome (`HG002/NA24385`) for GIAB cohorts; record counts are `n = 452,460` non-empty-ALT ClinVar `chr17+chr10` records (`152` empty-ALT skipped), `n = 27,939` `CMRG v1.00` PASS variants, and `n = 317,962` `HG002 v4.2.1 chr17+chr10` PASS variants.
4. **Input failure hypotheses tested:** (a) Silent `chr17` vs. `17` contig-prefix mismatch causing `0.00%` naive overlap; (b) `ALT="."` rows crashing allele indexing; (c) off-by-one `0-based BED` vs. `1-based VCF` boundary errors; (d) negative-control allele collision against real co-located multi-allelic ClinVar records.

## Summary of 5 Integrity Pillars

| Pillar | Status | Verified Finding |
|---|---|---|
| **1. Provenance, Identity & Coordinate Alignment** | **PASS** | `6/6` GRCh38 files matched exact expected byte lengths & SHA-256 checksums (`data/raw/download_manifest.json`). Caught `VCFv4.1` bare contigs (`clinvar.vcf.gz`) vs. `VCFv4.2` `chr`-prefixed contigs (`GIAB`). |
| **2. Unit of Independence & Within-Unit Consistency** | **PASS** | Clearly separates `N=1` (`HG002`) from variant record count `n`. Caught `54` real multi-allelic locus collisions in initial H1 negative-control draft and fixed to disjoint locus-absent alleles (`0/1,000` false merges). |
| **3. Solvability, Confounding & Missingness** | **PASS** | Caught and skipped **`152`** `ALT="."` rows in ClinVar `chr17+chr10` with explicit counter (`clinvar_skipped_empty_alt`). `0` malformed records across `CMRG` and `HG002` slices. |
| **4. Mathematical Scale & Signal Health** | **PASS** | `Ti/Tv` ratios match expected human reference bounds (`CMRG = 2.2037`, `HG002 chr17+chr10 = 2.2298`). `O(1)`-RAM `stream_vcf()` verified (`0.719 MB` peak Python heap from `25k` to `500k` variants; peak `56,949 var/s`). |
| **5. Blind Spots & No-Silent-Drop Gate** | **PASS** | All `5` blind spots logged in `metadata_forensics_report.json` and disclosed in `README.md` and `docs/STUDY_DESIGN.md`. |

- **Severity Counts:** **`BLOCKER = 0`**, **`MAJOR = 0`**, **`MINOR = 2`** (both transparently mitigated: bare-contig ClinVar normalization & `152` skipped empty-ALT rows).
