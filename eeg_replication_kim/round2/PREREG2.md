# PREREG2: KIM-2022 team, round 2 (PROTOCOL2012_SPEC.md binding)

**Written 2026-10-07 15:20 MDT.** This is before any round-2 predictor was computed and before any round-2 EEG-vs-learning association was run. Round-2 feature extraction had started, but no feature file had been opened.

**This is NOT blind.** The round-1 results are known to this team (`../REPORT.md`):
- Rest CAR frontal 8-12 Hz alpha vs the linear run slope: r = .17.
- Rest CAR alpha vs the log-run slope (with task term): r = .10.
- Session-1 ITI alpha: r = .34. Frontal delta: r ≈ .36.
- Single-session subjects weakened the effect.

The round-2 choices below come from PROTOCOL2012_SPEC and the caller's brief, not from those results. Where a choice was free, it is stated here, with the reason, before seeing any round-2 numbers.

## Verified facts that force deviations
- **No mastoid channels.** M1 and M2 are NOT in the data files.
  - Checked by downloading S01_RestingState.mat and S01_Session1.mat again: `EEG.data` and every `BCI.data{i}` are 62 × N.
  - The README says M1, M2, VEO, HEO, EKG and EMG "were not used for recording". They exist only in the .loc montage file.
  - So the brief's premise ("they are in the raw .mat files") is false. Round 1 did not drop them.
- **Reference used.** Following the spec ("with only one, use the nearest pair, e.g. TP7/TP8"), the reference is **linked TP7/TP8**: ref = (TP7 + TP8)/2.
  - In the .loc file these two channels sit directly next to M1 and M2 (polar angle 108° vs 98.6–99.4°, radius .406 vs .476).
  - The reference is subtracted from the continuous rest data, or from each ITI trial's time series, before Welch. Power is never re-referenced.
  - `reference_used` = "linked TP7/TP8 (M1/M2 not recorded)".
  - The recorded online reference is not documented in the README or the paper.

## Primary test
- **EEG source.** Session-1 RestingState: about 5 min of eyes-open rest at the start of session 1, before any BCI. This is the round-1 primary source.
  - The task EEG does not include early-practice segments that match 2012 better: the two session-1 practice runs were not saved.
- **Preprocessing** (identical to round 1 apart from the reference):
  - 0.5 Hz 4th-order zero-phase Butterworth high-pass on the continuous record.
  - Re-reference to linked TP7/TP8.
  - Cut into non-overlapping 2 s epochs. Welch per epoch: 1 s Hann, 50% overlap, 1 Hz bins.
- **Rejection** (round-1/Stieger rule, applied within the mastoid-referenced data):
  - Bad channels: robust z > 3 of the median-over-epochs log10 1-40 Hz power.
  - Bad epochs: |robust z| > 3 of the mean log broadband power over good channels.
- **Predictor.** Mean power over good epochs, then log10 of the mean of the 7-12 Hz bins (7..12 inclusive), per channel. No baseline correction and no relative power.
  - **Primary `alpha_all_mastoid`** = mean over all scalp channels except TP7/TP8 (the reference channels) and CB1/CB2 (cerebellar, non-10-20, excluded from the CAR in round 1). That leaves 58 channels, minus any bad channels.
  - `alpha_F3_mastoid` = F3.
  - `alpha_frontal_mastoid` = the mean of AF3/AF4/F3/F1/FZ/F2/F4.
- **Outcome.**
  - Per-run PVC comes from round-1 `results/run_pvc.csv`: 100·hits/(hits+misses), NaN if fewer than 5 valid trials. It is unchanged.
  - Per subject, OLS of PVC = a + r·ln(run index) over global run index 1..24 (session 1 = 1..12, session 2 = 13..24). There is no task term, as the brief specifies.
  - **lr_log = r** (PVC percentage points per unit ln(run)).
  - **init_perf** = mean PVC of the first 6 runs (session-1 part 1).
- **Sample.** Same as round 1: subjects with session-1 rest, reliable session-1 and session-2 BCI, and at least 18 valid runs. Expected n = 33.
- **Tests.**
  - (1) **Partial r**(alpha_all_mastoid, lr_log | init_perf). Residualise both variables on init_perf, then take Pearson r. The p-value uses df = n − 3.
  - (2) **Simple Pearson r**.
  - Both get a 95% percentile bootstrap CI: 10,000 resamples of subjects, with the partial correlation recomputed in each resample.
- **Verdict.** REPLICATED if partial r > 0 and p < .05; otherwise NOT REPLICATED.
  - The spec's verdict rule has only that one condition. We will add a descriptive note on whether the CI excludes .39 or .46.

## Secondary (reported, not part of the verdict)
- **Session-1 ITI** under the same linked TP7/TP8 reference:
  - All 300 session-1 trials; first 2000 samples (the 2 s pre-cue).
  - Per-trial high-pass on the whole trial, then re-reference, then Welch.
  - Same rejection, band and channel sets as the primary predictor.
  - Same partial and simple tests, at all-channel / F3 / frontal ROI.
- **F3 and the frontal ROI** for rest, with the same tests.

## Exploratory
- **Average reference (CAR excluding CB1/CB2, as in round 1).** The same tests for rest and ITI at all-channel / F3 / frontal. `alpha_all_car` uses the same 58 channels as the mastoid version.
- **FOOOF 1.1.**
  - Settings: 2-40 Hz, fixed aperiodic, peak_width_limits [2, 8], max_n_peaks 6, min_peak_height 0.05. These are the Wang reference implementation's settings.
  - Input: each subject×channel's mastoid-referenced rest spectrum (good-epoch mean).
  - Parameters, each averaged over channels (all-channel mean and F3): aperiodic offset, exponent, aperiodic power at 10 Hz, and periodic alpha (mean flattened 8-12 Hz).
  - Each is tested against lr_log (simple and partial r).
- **Whole-scalp map** of the partial and simple r at 7-12 Hz under the mastoid reference, with BH-FDR and a max-|r| permutation test (5000 permutations). Rest is primary; ITI is also shown.
- **Sensitivity checks:**
  - lr_log with a task (LR/UD) nuisance term, as in round-1 `logslope`.
  - The 8-12 Hz band.
  - Excluding subjects in whom TP7 or TP8 was flagged as a bad channel in the recorded-reference data.
  - Adding the single-session subjects (12-run ln slope).
- **Comparison of predictors.** Correlations between the mastoid, CAR and round-1 predictors.

## Run log (added 2026-10-07, after the analysis ran)
- The analysis ran once on the full data. The first run finished every statistic, but the figure code then crashed: F3 was a bad channel in 2 subjects, which gave NaN residuals in the scatter fit.
- The fix was a NaN mask in the figure code only. A harmless `@` was also replaced by `einsum` in the permutation loop, because macOS Accelerate printed spurious matmul warnings.
- The analysis was re-run with the same seed. Every statistic was identical. No design choice changed.
- No subject had TP7 or TP8 flagged in the recorded-reference data, so that sensitivity check equals the primary analysis.
