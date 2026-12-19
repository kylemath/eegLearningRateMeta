# Pooled He-lab test: analysis plan

Written 2026-10-07 by the main session, before any pooled statistic was computed.

**Honesty note.** The per-dataset results were already known when this was written:

| Dataset | ITI-alpha r | n |
|---|---|---|
| Stieger | +.04 | 62 |
| Kim | +.34 | 33 |
| Forenzo | +.06 | 25 |
| Wang (proxy) | +.47 | 39 |

The pooled estimate is therefore largely predictable. This plan only fixes the analysis choices, so that they can't be tuned afterwards.

**Question.** Across four independent samples from Bin He's BCI2000-style cursor-control studies, does session-1 frontal alpha predict the BCI learning slope?

## Data (one row per subject, primary-included subjects only)

| Dataset | Source table | Predictor column | Slope column | Baseline column | n |
|---|---|---|---|---|---|
| Stieger 2021 | `eeg_replication_stieger/results/subject_table_primary.csv` | `frontal_alpha` (session-1 ITI, CAR, absolute log10 8–12 Hz) | `slope` (PVC over training sessions 2..N) | `base` | 62 |
| Kim 2022 | `eeg_replication_kim/results/subject_table.csv` | `frontal_alpha_iti` | `slope` (24 runs) | `baseline_perf` | 33 with non-missing slope |
| Forenzo 2023 | `eeg_replication_forenzo/results/subject_table.csv` | `frontal_alpha_iti` (1 s pre-cue gap) | `slope` (days 1–5, within condition) | `baseline_perf` | 25 |
| Wang 2026 | `eeg_replication_wang/results/subject_table.csv` | `frontal_alpha_iti` (proxy: first 2 s of the released trial; no true ITI) | `slope` (10 runs, sessions 1–2) | `baseline_perf` | 39 |

All predictors are absolute log10 power with no baseline correction, as the PI addendum requires.

## Primary analysis
- **Method:** random-effects meta-analysis (DerSimonian–Laird) of the Fisher-z-transformed within-dataset Pearson r between predictor and slope. Each study's variance is 1/(n−3).
- **Report:**
  - the pooled r with its 95% CI and two-sided p;
  - τ², I² and Cochran's Q.
- **Verdict rule:**
  - REPLICATED: pooled r > 0 and p < .05.
  - NOT REPLICATED: p ≥ .05 and the CI upper bound < .5.
  - INCONCLUSIVE: anything else.

## Secondary analyses
1. **Individual-level pooled regression.** z(slope) ~ z(alpha), with both variables z-scored within dataset, n ≈ 159.
   - Without baseline, and with z(baseline) as a covariate.
   - Cluster-robust SE by dataset is not usable with only 4 clusters, so report ordinary SE and a permutation p, permuting within dataset (10,000 permutations).
2. **Leave-one-dataset-out** meta-estimates.
3. **Fixed-effect** (inverse-variance) estimate.
4. **Same pipeline, frontal delta (1–3 Hz, Stieger definition)**, exploratory:
   - Stieger `frontal_delta`
   - Kim `frontal_delta_iti`
   - Forenzo `frontal_delta13_iti`
   - Wang `frontal_delta_iti`
5. **Each dataset's own primary predictor** (Kim: rest alpha), exploratory.
6. **Excluding Wang**, whose predictor is only an ITI proxy and whose decoders adapt, exploratory.
