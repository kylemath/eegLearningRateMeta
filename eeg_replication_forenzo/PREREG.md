# Pre-registration: Forenzo et al. 2023 (MI + overt spatial attention BCI), test of Mathewson, Maclin et al. 2012

**Written: 2026-10-07 12:04 MDT**, before any EEG feature was related to any performance measure and before any
per-subject performance distribution was examined. What had been inspected at this point: the figshare/KiltHub record
(article 23677098), README, the paper (bioRxiv 10.1101/2023.02.20.529307 and the PMC author manuscript PMC10803074),
the zip member list of Subject01 (33 run files), and ONE run file (Subject01 2D MIOSA2 R01) to learn the file format and
verify the trial timing. Binding: `../COMMON_SPEC.md`. Code reused from `../eeg_replication_stieger/code/`.

## Dataset facts used for the design (verified from files + paper)
- 25 subjects (19 BCI-naive, 6 with prior BCI experience per the paper; per-subject experience labels are NOT in the
  data files or the main text; the supplement (Fig. S3) could not be retrieved). 5 sessions on 5 different days.
- Day 1 and day 2: 1D cursor control only, LR and UD axes x {MI, OSA, MIOSA} x 3 runs = 18 runs/day.
  Days 3-5: 2D only, {MI, OSA, MIOSA, MIOSA1 (MI/OSA), MIOSA2 (OSA/MI)} x 3 runs = 15 runs/day. 25 trials/run.
  File "Session" numbers are counted per axis: LR/UD Session 1,2 = days 1,2; 2D Session 1,2,3 = days 3,4,5.
- Day-1 task order was identical for all subjects (order itself not stated); later days randomized (LR before UD on day 2).
- Trial: 1 s blank ITI -> 2 s target cue -> feedback up to 6 s (hit / miss / abort) -> 1 s frozen post-feedback.
  `event.latency` marks feedback (cursor) onset; target onset = latency - 2000 ms (verified with HEOG in an OSA run:
  saccades to the target begin ~1.7 s before latency). `outcome`: 1 hit, 0 abort, -1 miss.
- EEG: Neuroscan 64-ch Quik-Cap, 1000 Hz, reference between CZ and CPZ; 68 data rows = 64 labelled + 4 unlabelled aux.
  After dropping M1/M2 the 62 channels are exactly the Stieger 2021 montage. No rest recording; no artifact/noise flags.

## PRIMARY TEST (one confirmatory test)
- **Predictor (frontal_alpha; eeg_source = "task")**: Stieger pipeline definition. Day-1 (all 18 day-1 runs) pre-cue
  ITI: the 1 s blank-screen ITI immediately before target onset, [latency-3000, latency-2000) ms. 0.5 Hz high-pass
  (4th-order zero-phase Butterworth), common-average reference over good channels excluding CB1/CB2 (run-wise noisy
  channels, robust z of log variance > 3 or flat, excluded from the CAR because this dataset has no noise-channel flag),
  Welch PSD (1 s Hann, 50 % overlap, 1 Hz bins), then exactly Stieger `02_analyze.predictors()`: subject-level bad channels
  (robust z of median log broadband 1-40 Hz power > 3) set to NaN, bad trials (|robust z| of mean log broadband power > 3)
  dropped, power averaged over trials, log10, 8-12 Hz band mean, averaged over the available channels of
  {AF3, AF4, F3, F1, FZ, F2, F4}.
  Deviation from Stieger forced by the design: the blank ITI is 1 s here (2 s in Stieger), so each trial's Welch estimate is
  a single 1 s Hann segment; there is no dataset artifact flag. `frontal_alpha_iti` = same value (for pooling).
- **Outcome (slope; unit_type = "session" (day))**: PVC = hits / (hits + misses) (aborts excluded) for each
  condition x day cell (condition = axis x task, 11 conditions; each cell = 3 runs = 75 trials; cell NaN if < 10 hits+misses).
  Because the task mix changes across days, the slope is the per-subject **within-condition OLS slope of PVC on day**
  (days 1-5): for each subject, OLS of PVC_cd on day with a separate intercept for each condition (condition fixed
  effects), i.e. slope = sum_c sum_d (d - dbar_c)(y_cd - ybar_c) / sum_c sum_d (d - dbar_c)^2, in PVC points per day.
  This is the per-subject (no-pooling) analogue of the session-level mixed model with condition fixed effects and per-subject
  random slopes; it was preferred as primary over BLUPs because (i) the spec asks for an OLS slope, (ii) BLUPs can collapse
  if the random-slope variance is estimated at the boundary with n = 25, and (iii) with a balanced design BLUPs are
  near-linear shrinkages of this slope. It weights conditions by their information about the slope (2D conditions,
  3 days each, carry 10/13 of the weight; each 1D condition contributes its day-2 minus day-1 change).
- **Inclusion**: day-1 EEG available and >= 4 conditions with >= 2 valid days.
- **Test**: Pearson r (two-sided, alpha .05) of frontal_alpha vs slope; 95 % percentile bootstrap CI (10,000 resamples);
  Spearman rho. Hypothesised direction (Mathewson 2012): positive.
- **Verdict rule (same as Stieger)**: REPLICATED if r > 0 and p < .05; NOT REPLICATED if p > .05 and the 95 % CI excludes
  r = .5; otherwise INCONCLUSIVE. (With n = 25 the CI half-width is ~.35, so this dataset alone is expected to be weak;
  its main purpose is pooling with Stieger and the other He-lab datasets.)
- **Covariate regression**: slope ~ frontal_alpha + baseline_perf (day-1 PVC, mean of the 6 day-1 condition PVCs),
  standardized OLS. Prior BCI experience: included if per-subject labels can be obtained; otherwise not (reported).

## EXPLORATORY (labelled; no confirmatory status)
- Predictors (same pipeline): frontal delta 1-4 Hz (spec; also 1-3 Hz = Stieger's definition), frontal alpha 7-13 Hz,
  posterior alpha {PO3, POZ, PO4, O1, OZ, O2} (spec set; also Stieger's set + PZ), central mu {C3, CZ, C4} (spec; also
  Stieger's 8-channel set), FZ alone; alternative windows: 2 s pre-cue [-4000, -2000) (Stieger window length; includes
  previous trial's frozen post-feedback screen), target window [-2000, 0); raw (recorded) reference; earliest EEG only
  (first 3-run block of day 1, assuming the fixed day-1 order starts with LR MI - unverifiable).
- Outcomes: (a) mean of within-condition z-scored slopes (condition slope z-scored across subjects, then averaged);
  (b) mixed-model BLUP slopes (PVC ~ condition + day, random intercept + day slope per subject); (c) 2D-only slope
  (days 3-5; no overlap with the predictor day); (d) 1D-only day-2 minus day-1 change; (e) log-day FE slope;
  (f) last-minus-first (mean over conditions of last-day minus first-day PVC); (g) normalized gain;
  (h) run-level within-condition FE slope (run index 1..9 or 1..6 within condition); per-task-family slopes (MI, OSA, MIOSA).
- Whole-scalp channel map of r (alpha, delta) with BH-FDR and max-|r| permutation (5000).
- Split-half reliability: predictor (odd/even trials); slope (odd/even trials within each cell, and random condition halves).
- Power for r = .5 and r = .3 at the achieved n. Baseline PVC vs slope; frontal alpha vs baseline/mean PVC.

## Amendment 1 — 2026-10-07 12:39 MDT (PI addendum, COMMON_SPEC rule 7; received before any EEG-vs-learning association was computed)
The PI specified that the primary predictor must be ABSOLUTE log10 band power (no baseline/pre-stimulus normalisation,
no dB/ERD/percent change, no relative band/total power). The primary predictor registered above already satisfies this:
it is absolute log10 Welch power (uV^2/Hz) of the 8-12 Hz band in the pre-cue ITI, computed from the raw (uncorrected,
continuous, DC-offset) EEG in the KiltHub files; the ITI is the measurement window, not a baseline for normalisation.
No change to the primary test. The files are raw, not baseline-corrected. No relative or baseline-corrected variant is
planned; if any is reported it will be labelled exploratory. At the time of this amendment no association between any
EEG feature and any performance measure had been computed (extraction was at 4/25 subjects).
