# Pre-registration: KIM-2022 team (Mathewson et al. 2012 replication, COMMON_SPEC.md binding)

**Written: 2026-10-07 12:05 MDT**, before any EEG-vs-learning association was computed and before any PVC value, learning
curve or slope was looked at. What had been inspected: README.pdf, the paper's Methods, IntervalData.xlsx, the file
listing, the structure of S01_RestingState/S01_Session1 (fields, channel count, trial order), rest-spectra sanity for 5
subjects (no behaviour), and the number of valid (hit+miss) trials per run for S01-S06 session 1 (range 9-25 of 25).

## Dataset facts used for the design (verified)
- figshare 21644429 (CC BY 4.0), 182 files, 55.9 GB. Per subject: `Sxx_RestingState.mat` (~5 min, eyes OPEN per the paper,
  start of session 1, before any BCI), `Sxx_Session1/2.mat` (BCI), `Sxx_Intervention1/2.mat` (20-min intervention EEG; not
  needed, not downloaded). 62 EEG channels (68channelBCI.loc minus M1, M2, VEO, HEO, EKG, EMG; includes CB1/CB2), 1000 Hz.
- Each session file = 300 trials = 12 runs x 25 trials, in order: part 1 = LR runs 1-3, UD runs 4-6; ~20 min intervention;
  part 2 = LR runs 1-3, UD runs 4-6 (`prePostIntervention` pre/post; `runNumber` resets). Session 1 also had one LR and one
  UD practice run before part 1 that were NOT saved. Trial = 2 s ITI (pre-cue) + 2 s target + up to 6.04 s feedback + 1 s.
  `result` = hit / miss / invalid (invalid = no target reached within 6 s, i.e. Stieger's "timeout").
- Groups (IntervalData.xlsx, paper): crossover-type design. MM (meditation both sessions, n=10), MC (meditation S1, control S2,
  n=12), CM (control S1, meditation S2, n=15). Groups were assigned AFTER session-1 part 1 to balance part-1 performance.
  Inter-session interval 2-28 days.
- Exceptions (README): S06 session 2 unreliable (experimental error) -> not used. S15 and S25 have session 1 only; S31 has
  session 2 only (no session-1 BCI data, but has a RestingState file).

## PRIMARY TEST (one confirmatory test)
- **Predictor (`frontal_alpha`, eeg_source = "rest"):** session-1 RestingState. Continuous record high-passed at 0.5 Hz
  (4th-order zero-phase Butterworth), common-average reference over all channels except CB1/CB2, cut into consecutive
  non-overlapping 2 s epochs; per epoch Welch PSD (1 s Hann, 50% overlap, 1 Hz bins). Bad channels = robust z > 3 of the
  median-over-epochs log broadband (1-40 Hz) power; bad epochs = |robust z| > 3 of mean log broadband power over good
  channels (i.e. exactly the Stieger rejection rule). Power averaged over good epochs, then log10 of the mean 8-12 Hz power
  (bins 8..12 inclusive) per channel, then averaged over the good channels of ROI {AF3, AF4, F3, F1, FZ, F2, F4}
  (all 7 exist in this montage).
- **Outcome (`slope`):** per run, PVC = 100 x hits/(hits+misses) (invalid trials excluded; run set to NaN if < 5 valid
  trials). Per subject, OLS of run PVC on the **global chronological run index 1..24** (session 1 runs = 1..12, session 2
  runs = 13..24), with a task (LR/UD) indicator as nuisance regressor; slope = run-index coefficient (pp per run).
  With the balanced design this equals the mean of the LR and UD slopes. **Choice: run index, not a session-aware model**
  (decided now): it is the COMMON_SPEC definition, and with only two sessions a session-aware model splits learning into a
  within-session slope and a between-session jump, which are reported as exploratory outcomes below.
- **Inclusion:** subjects with session-1 rest, reliable session-1 AND session-2 BCI data, and >= 18 of 24 runs with valid
  PVC. Expected n = 33 (37 minus S06, S15, S25, S31).
- **Test:** Pearson r(frontal_alpha, slope), two-sided p, 95% percentile bootstrap CI (10,000 resamples), Spearman rho.
  Predicted direction (2012): positive.
- **Regression (reported, not the verdict):** z(slope) ~ z(frontal_alpha) + z(baseline PVC) + group (MM, MC dummies; CM
  reference). Baseline PVC = mean PVC of the session-1 part-1 runs (runs 1-6; for per-task outcomes the 3 runs of that
  task). Note: baseline runs are part of the slope's data (regression-to-the-mean coupling expected, as in Stieger).
  Also with the binary session-1 intervention (meditation = MM+MC vs control = CM) instead of the 3-level group.
- **Verdict rule (same as Stieger team):** REPLICATED if r > 0 and p < .05. NOT REPLICATED if p >= .05 and the bootstrap CI
  upper bound < .5 (excludes the original magnitude), or if r < 0 with p < .05. Otherwise INCONCLUSIVE.

## SECONDARY: pooling measure (session-1 ITI, defined exactly as in the Stieger pipeline)
- `frontal_alpha_iti`: all 300 session-1 trials; per trial 0.5 Hz high-pass on the whole trial, CAR excluding CB1/CB2
  (Kim provides no flagged noise channels and no artifact flag, so those two Stieger steps are vacuous), ITI = first 2000
  samples (2 s pre-cue), Welch 1 s Hann 50%, 1 Hz bins; robust-z bad channels/trials as above; trial-mean power, log10 of
  8-12 Hz, ROI mean over the same 7 frontal channels. `frontal_delta_iti`: same with **1-3 Hz** (the Stieger delta band,
  for poolability; a 1-4 Hz version is stored as `frontal_delta_iti_1to4`).
- Tested against the same primary slope: Pearson/Spearman/bootstrap CI, labelled secondary. Not part of the verdict.

## EXPLORATORY (labelled; no confirmatory status; uncorrected unless stated)
- Rest: frontal delta (1-4 Hz), posterior alpha {O1, OZ, O2, PO3, POZ, PO4}, central mu {C3, CZ, C4} 8-12 Hz, frontal alpha
  7-13 Hz. ITI equivalents of these. Alternative ITI sources: part-1-only (pre-intervention) ITI; target window (2-4 s).
- Per-task slopes: LR and UD separately (OLS on global run index of that task's 12 runs).
- Outcomes: (a) within-session-1 slope (runs 1..12, task indicator); (b) session-2 minus session-1 gain (mean PVC of all
  session-2 runs minus all session-1 runs); (c) log-run-index slope; (d) last-minus-first (mean of last 6 runs minus first
  6 runs); (e) session-aware model per subject: PVC ~ run-within-session + session + task (within-session slope).
- Whole-scalp channel map of r (rest alpha and delta vs primary slope) with BH-FDR and max-|r| permutation (5000).
- Split-half reliability: predictor (odd/even epochs), slope (odd/even runs, Spearman-Brown).
- Power for r = .5 and r = .3 at the achieved n.
- Sensitivity: include the single-session subjects (S06, S15, S25: session-1 12-run slope; S31: session-2 12-run slope);
  correlations within session-1 meditation vs control subgroups; raw reference instead of CAR.

## Amendment 1 (2026-10-07 12:42 MDT): PI addendum on absolute power (COMMON_SPEC rule 7)
The PI's addendum says the primary predictor must be ABSOLUTE log10 band power, with no baseline correction and no relative
power. The primary predictor above already meets this. It is absolute log10 Welch power (8-12 Hz) of the eyes-open
resting EEG, with no baseline normalisation and no division by total power. The same holds for the ITI pooling measure.
The Kim files are raw, not baseline-corrected: DC offsets are present and no filtering was applied beyond acquisition.
So no change to the design is needed.
Disclosure: the addendum arrived after this pre-registration was written. It also arrived after one code-debugging run of
02_analyze.py on a partial feature set (n = 10 primary subjects, extraction still in progress), which did compute
associations. The design above was not changed after that run. The primary analysis is run once, unchanged, on the full data.
