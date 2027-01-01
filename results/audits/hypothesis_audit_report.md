# Stage 02 — Hypothesis & Counterfactual Stress-Test Audit (`bio-variant-auditor-cli` v1.1.0)

## Phase 0 — Hypothesis Card
- **H1 (`ROBUST`):** Representation-mismatch recovery on ClinVar `chr17+chr10` + real GIAB `CMRG`/`HG002` normalization pass-2 idempotency with `0` false merges.
- **H2 (`ROBUST`):** Real GRCh38 `CMRG v1.00` carries higher `LowMap`/`SegDup` blind-spot burden than `HG002 v4.2.1` (`chr17+chr10` and `chr17`/`chr10` strata), reported alongside matched-CMRG-BED control.
- **H3 (`CONTEXT_OR_PROXY_DEPENDENT`):** Noisy binomial negative control + multi-regime synthetic calibration stress panel (not clinical FFPE validation).

## Counterfactual Perturbation Matrix

### H2 — Control-Chromosome Stratification Stability
| Perturbation | HG002 PASS | HG002 Blind-Spot Rate | Odds Ratio | Fisher p | Passed |
|---|---:|---:|---:|---|:---:|
| `control_stratum=chr17_only` | `106,992` | `7.88%` | **`2.8417`** | `< 1e-300` | `PASS` |
| `control_stratum=chr10_only` | `210,970` | `7.88%` | **`2.8424`** | `< 1e-300` | `PASS` |

### H3 — Threshold Sweep (Noisy Binomial Neg. Ctrl + Strong Spikes)
| Perturbation | Strong Recall | Noisy HG002 FPR | Passed |
|---|---:|---:|:---:|
| `skew=0.85,low_vaf_max=0.08` | **`100.00%`** | `0.10%` | `PASS` |
| `skew=0.9,low_vaf_max=0.1` | **`100.00%`** | `0.00%` | `PASS` |
| `skew=0.95,low_vaf_max=0.15` | **`100.00%`** | `0.00%` | `PASS` |

## 4-Tier Non-Overstated Verdicts
- **`H1`:** `ROBUST`
- **`H2`:** `ROBUST`
- **`H3`:** `CONTEXT_OR_PROXY_DEPENDENT`
