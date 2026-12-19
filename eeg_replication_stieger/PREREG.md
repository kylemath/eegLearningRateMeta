# Pre-registration (written before any performance data or any correlation was inspected)
Written: 2026-10-06, after downloading/inspecting the structure of 8 session-1 files only (trial counts, channel labels, no analysis of learning).

Data facts used for design: each session = 450 trials = 3 tasks (LR, UD, 2D) x 150 trials, 62 ch, 1000 Hz. Session 1 = baseline BCI session ~8 wk before
training (MBSR vs control intervention in between); sessions 2..7/11 = training sessions. Each trial starts with a 2 s inter-trial interval (ITI),
then 2 s target presentation, then feedback. No separate eyes-closed rest recording exists.

## PRIMARY TEST (confirmatory, one test)
- Predictor: SESSION 1 ITI (-2000..0 ms) log10 alpha (8-12 Hz) Welch power (1 Hz resolution, 1 s Hann windows, 50% overlap, 0.5 Hz highpass,
  common-average reference excluding CB1/CB2/noisy channels), averaged over the frontal ROI {AF3, AF4, F3, F1, FZ, F2, F4}, trials with artifact flag=1 excluded.
  Power averaged across trials (then log) per channel; ROI = mean of log power over good channels.
- Outcome: within-subject OLS slope of session PVC (hits/(hits+misses), timeouts excluded, artifact trials excluded; mean of the 3 task PVCs per session)
  against session index over TRAINING sessions 2..last (sessions 2..N, N=7 or 11). Slope in PVC percentage points per session.
- Inclusion: subjects with session 1 and >=4 training sessions (2..) with valid PVC.
- Test: Pearson r (two-tailed alpha=.05) between predictor and slope; Spearman and bootstrap CI (10000) reported. Hypothesis direction (from Mathewson 2012): positive r.
- Verdict rule: REPLICATED if r>0 and p<.05 two-tailed; NOT REPLICATED if r's 95% bootstrap CI excludes the original magnitude (r~.5) and p>.05;
  otherwise INCONCLUSIVE.

## SECONDARY (labelled exploratory, no confirmatory status, no correction beyond what is stated)
- Delta (1-3 Hz) frontal ROI; posterior alpha ROI {PO3,POZ,PO4,O1,OZ,O2,PZ}; sensorimotor mu ROI {C3,C1,CZ,C2,C4,CP3,CPZ,CP4}.
- Whole-scalp channel map of Pearson r (alpha and delta), FDR (BH) across 62 channels, plus cluster-free permutation max-r correction.
- Regression: slope ~ predictor + session-1 PVC (baseline performance) [+ intervention group (MBSR) and age as further covariates].
- Per-task outcomes (LR, UD, 2D), 2D being the hardest. Alternative outcomes: slope over sessions 1..N; log-session fit; last-minus-first(2) difference of
  mean of last 2 vs first 2 training sessions. Alternative predictor windows: target period (0-2000 ms); raw (recorded) reference; alpha band 7-13 Hz; single electrode FZ.
- Sensitivity of the verdict to these choices is tabulated; none can change the primary verdict.
