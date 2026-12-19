# PREREG2 — Forenzo 2023 (KiltHub 23677098), round 2 (2012 protocol)

Written 2026-10-07 15:17 MDT, before any round-2 EEG-vs-learning association was computed, and before any
round-2 EEG was extracted. Binding specs: `PROTOCOL2012_SPEC.md`, `COMMON_SPEC.md`.

## Not blind
This round is NOT blind. I know the round-1 results for this dataset (`../REPORT.md`): frontal 8–12 Hz alpha
(common-average reference, day-1 1 s pre-cue gap) vs the linear within-condition PVC slope r = +.06 (n = 25);
vs the within-condition log-day slope r = +.07; the raw-reference (CZ/CPZ recording reference) variant r = .18;
frontal alpha correlated .36 with mean PVC. The choices below follow the 2012 paper and the round-2 spec,
not those numbers, but the reader should know they were seen.

## Data
- 25 subjects. Only the 18 day-1 runs per subject (files `SubjectXX_Session1_LR_*` and `SubjectXX_Session1_UD_*`;
  2D "Session1" is day 3 and is excluded) are fetched, with HTTP range requests on each subject zip's members,
  decompressed, processed, and deleted.
- Behaviour is reused from round 1 (`../results/cell_pvc.csv`, `../results/run_table.csv`).

## Primary test
- **Reference:** linked mastoids, (M1+M2)/2, applied to the continuous run after a 0.5 Hz high-pass
  (4th-order zero-phase Butterworth, as round 1), i.e. spectra are computed from re-referenced time series.
  - Mastoid fallback rule (decided now): per run, M1 and M2 are checked with the round-1 robust-z rule on log
    broadband variance (z > 3, z < −6 or flat, computed over the 64 labelled channels). If either mastoid is flagged in
    more than half of a subject's day-1 runs, that subject uses (TP7+TP8)/2 for all runs, and this is recorded in
    `reference_used`. If TP7/TP8 are also bad, the recorded reference (between CZ and CPZ) is used.
- **EEG source:** same as round 1 primary — the 1 s blank pre-cue gap [latency−3000, latency−2000) ms of every trial
  in all 18 day-1 runs. Welch, 1 s Hann, 1 Hz bins. Trial/channel rejection identical to round 1 (`predictors()` in
  `../code/02_analyze.py`: channels noisy in > half of the runs or robust-z of median broadband log power > 3 are
  dropped; trials with |robust z| of mean broadband log power > 3 are dropped). Spectra averaged over trials.
- **Predictor:** absolute log10 of mean power over the 7, 8, …, 12 Hz bins, no baseline correction.
  - PRIMARY: mean over all scalp channels (the 62-channel round-1 set minus CB1/CB2 = 60 channels; M1/M2 are the
    reference and excluded; bad channels excluded) of per-channel log10 alpha power.
  - Also F3, and the round-1 frontal ROI (AF3, AF4, F3, F1, FZ, F2, F4).
- **Outcome (learning rate):** per subject, the within-condition fit PVC = a_cond + r·ln(day) over days 1–5 (separate
  intercept per condition, common slope r; conditions with ≥ 2 days; ≥ 4 such conditions required), PVC per
  subject×condition×day cell from round 1 (hits/(hits+misses), cells with < 10 hit+miss trials = NaN). This is round 1's
  `slope_log`.
- **Initial performance:** day-1 PVC = mean of the subject's six day-1 condition-cell PVCs (round 1 `base`).
- **Test:** partial Pearson correlation of predictor and learning rate controlling initial performance (residualise
  both on init_perf; p from t with n−3 df), and the simple Pearson r. 95% percentile bootstrap CIs, 10,000 subject
  resamples (seed 2012).
- **Verdict:** REPLICATED iff partial r > 0 and p < .05 for the primary (all-channel mean, mastoid reference,
  pre-cue source). Otherwise NOT REPLICATED (INCONCLUSIVE only if the pipeline cannot be completed for ≥ 20 subjects).

## Secondary / exploratory (labelled as such)
- **Whole-run continuous day-1 spectrum** (requested): same reference and filter; Welch with 1 s Hann windows, 50%
  overlap, over each whole day-1 run; 1 s segments whose mean broadband (1–40 Hz) log power over good channels has
  |robust z| > 3 within the run are dropped; segment-mean spectra averaged over the 18 runs (weighted by segments).
  Same predictors and tests.
- Same tests under the common average reference (round-1 CAR, recomputed from the same extraction).
- FOOOF 1.1 on the pre-cue mastoid-referenced spectra per channel (2–40 Hz, fixed aperiodic, peak_width_limits
  [2, 8], max_n_peaks 6, min_peak_height 0.05 as the Wang reference): aperiodic offset, exponent, aperiodic power at
  10 Hz, periodic alpha (mean flattened 8–12 Hz). Channel parameters averaged over all scalp channels and at F3;
  simple and partial r with learning rate.
- Whole-scalp map of per-channel r (and partial r) at 7–12 Hz under the mastoid reference, BH-FDR.
- Linear-day slope (round-1 primary outcome) as a sensitivity outcome.

## Outputs
`round2/code/`, `round2/results/subject_table_round2.csv` (spec columns), `round2/figures/`. The report text is
returned to the caller (subagents cannot write REPORT files).

## Amendment 1 (2026-10-07 15:22 MDT; before any round-2 association was computed)
A data-quality check of the M1/M2 channels (Subject01 and Subject12, day-1 LR_MI run 1; recorded reference;
0.5 Hz high-pass) shows that they are not usable mastoid EEG in this dataset:
- Subject01: SD 149/142 µV vs 11/9 µV at TP7/TP8; broadband power 100–1000× the neighbours at 1–5 Hz;
  8–12 Hz correlation with the ipsilateral TP channel .01–.15 and with ANY scalp channel ≤ .15
  (a real mastoid, referenced near the vertex, would correlate strongly with TP7/TP8); M1–M2 correlation .40 broadband,
  ≈ .04 at 2–30 Hz.
- Subject12: M1 SD 177 µV, uncorrelated with every channel; M2 flat (SD 0.5 µV).
- In Subject01's 18 day-1 runs the pre-registered robust-z rule flags BOTH M1 and M2 in every run, which triggers the
  pre-registered fallback anyway.
Re-referencing to (M1+M2)/2 would add a large, brain-unrelated, subject-specific noise signal to every channel, so
"alpha" would mostly index M1/M2 noise. Following the round-2 spec's own fallback ("with only one, use the nearest pair,
e.g. TP7/TP8"), the PRIMARY reference is therefore **(TP7+TP8)/2 for every subject** (one reference for all subjects),
unless TP7 or TP8 is flagged noisy in more than half of a subject's day-1 runs (then the recorded reference, noted in
`reference_used`). Under this reference TP7/TP8 are excluded from all channel averages (all-channel mean = 58 scalp
channels: 64 labelled minus M1, M2, CB1, CB2, TP7, TP8; bad channels excluded). The extraction also stores per-run
M1/M2 diagnostics (8–12 Hz correlation with TP7/TP8, max |r| with any scalp channel, SDs) for all subjects, which will be
reported. The literal (M1+M2)/2 result is reported as exploratory, with the same tests, so the reader can see it.
Columns `alpha_*_mastoid` in `subject_table_round2.csv` hold the primary (TP7/TP8) values; the literal M1/M2 values are
in extra columns `alpha_*_m1m2`.
