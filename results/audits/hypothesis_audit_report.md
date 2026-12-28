# Stage 02 — Hypothesis & Counterfactual Stress-Test Audit (`bio-variant-auditor-cli`)

## Phase 0 — Hypothesis Card
- **H1:** Canonical contig + Tan et al. trimming + multi-allelic splitting recovers `100%` of equivalent alleles missed by naive matching with `0` false merges on disjoint negative controls.
- **H2:** Real GRCh38 `CMRG v1.00` carries higher `LowMap`/`SegDup` blind-spot burden than `HG002 v4.2.1` (`OR >= 2.0`, `p < 1e-100`).
- **H3:** Exact Fisher strand bias + `F1R2`/`F2R1` orientation screening catches injected `PASS` `FFPE`/`8-oxoG`/SB calibration artifacts (`recall >= 95%`) with `< 1%` FPR on real clean `HG002` negative controls.

## Counterfactual Perturbation Matrix

### H2 — Control-Chromosome Stratification Stability
| Perturbation | HG002 PASS | HG002 Blind-Spot Rate | Odds Ratio | Fisher p | Passed |
|---|---:|---:|---:|---|:---:|
| `control_stratum=chr17_only` | `106,992` | `7.88%` | **`2.8417`** | `< 1e-300` | `PASS` |
| `control_stratum=chr10_only` | `210,970` | `7.88%` | **`2.8424`** | `< 1e-300` | `PASS` |

### H3 — Threshold Perturbation Sweep (`skew` & low-VAF cutoff)
| Perturbation | Spike-In Recall | Clean HG002 FPR | Passed |
|---|---:|---:|:---:|
| `skew=0.85,low_vaf_max=0.08` | **`100.00%`** | `0.00%` | `PASS` |
| `skew=0.9,low_vaf_max=0.1` | **`100.00%`** | `0.00%` | `PASS` |
| `skew=0.95,low_vaf_max=0.15` | **`100.00%`** | `0.00%` | `PASS` |

## 4-Tier Non-Overstated Verdicts
- **`H1`:** `ROBUST` (`452,460/452,460` rescued, `0/1,000` false merges, `0/8` BED boundary errors).
- **`H2`:** `ROBUST` (passes full slice + `chr17`-only + `chr10`-only perturbations).
- **`H3`:** `ROBUST` (scoped strictly to Controlled Sensitivity Calibration Panel vs. clean real `HG002` negative control).

## Untested Space & Human Scientific Ownership
1. Should a future release ship an indexed `pyfaidx`/`htslib` optional extra for genome-wide `--fasta` left-alignment on 3 GB GRCh38?
2. Before clinical somatic deployment, validate `bva audit` against an independent matched-normal FFPE tumor cohort with orthogonal confirmation.
3. Confirm whether project CI pipelines should treat `QG5` (`LowMap`/`SegDup` >= 5%) as `WARN` (exit `2`) or hard `FAIL` (exit `1`) for diagnostic panels.
