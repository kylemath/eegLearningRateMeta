# Pooled He-lab test: session-1 frontal alpha vs BCI learning slope

**Verdict: REPLICATED by the pre-registered rule, but the result is weak and fragile.**
- Pooled r = +.21, 95% CI [.01, .40], p = .043, n = 159 across 4 samples.
- The effect is much smaller than the original r ≈ .5, which lies outside the CI.
- It depends on the two smaller datasets (Kim and Wang). Leaving out either one makes it non-significant.

Plan: `PREREG.md`, written before any pooled statistic but after the per-dataset results were known. Code: `code/pool.py`. Output: `results/pool_stdout.txt`, `results/pooled_results.json`, `figures/forest_pooled.png`.

## Primary: random-effects meta-analysis
Predictor: session-1 inter-trial frontal alpha, absolute log10 8–12 Hz power.

| Dataset | n | r | p | Predictor window |
|---|---|---|---|---|
| Stieger 2021 | 62 | +.04 | .77 | 2 s ITI |
| Kim 2022 | 33 | +.34 | .051 | 2 s ITI |
| Forenzo 2023 | 25 | +.06 | .77 | 1 s pre-cue gap |
| Wang 2026 | 39 | +.41 | .009 | first 2 s of the released trial (a proxy; no ITI was released) |
| **Random effects (DerSimonian–Laird)** | **159** | **+.21 [.01, .40]** | **.043** | |
| Fixed effect | 159 | +.20 [.04, .35] | .013 | |

- Heterogeneity: Q = 4.8 (p = .19), I² = 38%, τ² = .017.

## Secondary
- **Pooled individual-level regression** (variables z-scored within dataset), slope on alpha:
  - β = .20 [.04, .35], p = .013 (within-dataset permutation p = .014);
  - with baseline performance added, β = .21 [.06, .36], p = .008 (permutation p = .009).
- **Leave one dataset out:**

  | Dataset left out | Pooled r | p |
  |---|---|---|
  | Stieger | +.31 [.10, .48] | .003 |
  | Kim | +.18 | .19 |
  | Forenzo | +.25 | .054 |
  | Wang | +.13 [−.06, .32] | .19 |

## Exploratory
- **Frontal delta (1–3 Hz):** pooled r = +.19 [−.03, .38], p = .087.
  - Per dataset: Stieger −.05, Kim +.36, Forenzo +.36, Wang +.20.
- **Each team's own primary predictor** (Kim uses rest alpha instead of ITI alpha): pooled r = +.19 [−.03, .39], p = .092.

## Interpretation
- **Effect size.** There is a small positive pooled association. It is about .2, not .5, and the evidence is weak.
- **Fragility.**
  - The result rests on the Wang predictor, which is a proxy and comes from runs where the decoder adapted alongside the user.
  - Wang's team found the effect is not specific to frontal alpha: beta, theta and broadband power predict as well, and the scalp map is global.
  - The largest and cleanest dataset (Stieger, n = 62, 6–10 training sessions over weeks) is null.
- **Timescale.** In the samples where it appears, it tracks short-horizon learning (2 sessions: Kim; 1D runs over 2 sessions: Wang). It is absent over longer horizons:
  - Stieger: weeks of training.
  - Forenzo: 5 days.
  - Wang's later 2D phase, where the sign reverses (r = −.33).
- **Strength of the claim.** These ITI-based pooled tests were not the teams' pre-registered primaries for Kim and Wang. Read the result as hypothesis-generating support for a modest effect on early learning, not as a confirmation of the original effect.
