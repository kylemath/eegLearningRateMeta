# Pre-registration, round 2 (2012 protocol): EEG-VML reaching dataset (Zenodo 1434949)

**Written: 2026-10-07 15:17 MDT, before any round-2 EEG-vs-learning association was computed.**

**This is NOT a blind pre-registration.** Round 1 on this dataset is finished and known: average reference, frontal 8–12 Hz pre-rest alpha vs ln-trial slope gave r = −.17 [−.44, .13], n = 34, and several whole-session measures were weakly *negative*. Round 2's choices come from the 2012 paper (Mathewson et al. 2012, Psychophysiology 49:1558) via `PROTOCOL2012_SPEC.md`, not from the round-1 results. The behavioural outcome and the EEG source are kept identical to round 1 so that only the reference, band and channel set change.

What I looked at before writing this (no new association):
- `channels.csv`: 120 labels. TP9 and TP10 are both recorded channels. TPP9h is NOT in the channel list: it is the implicit recording reference (all zeros).
- Round-1 QC features: raw-reference 10 Hz power at TP9 is tiny (0.006–0.8 µV²/Hz), as expected for an electrode next to the TPP9h reference. TP10 is similar in size to Fz. Neither TP9 nor TP10 was flagged bad in any subject by the round-1 bad-channel rule.

## Reference (primary): linked mastoids = (TP9 + TP10)/2
- The data are recorded against TPP9h (left, near-mastoid). TP9 and TP10 are the standard 10-05 mastoid-adjacent sites and are both recorded. So linked mastoids are computed directly: x_LM(ch) = x(ch) − (x(TP9) + x(TP10))/2.
  - This is the spec's first-listed option, "(TP9+TP10)/2". TPP10h does not exist in this montage, so the lead's suggested "(0 + TPP10h)/2" form is not possible. (TP9+TP10)/2 is the same idea using the true mastoid pair, and the recorded TPP9h sits 1 cm from TP9 anyway.
  - Fallback, pre-specified: if TP9 or TP10 is bad in a subject, use the TP7/TP8 pair for that subject, and record it in `reference_used`.
- Re-referencing is applied to the continuous time series (after the 0.5 Hz high-pass), before the spectra are computed.
- TP9 and TP10 themselves are excluded from all channel means and maps under the mastoid reference (they become ±(TP9−TP10)/2), and also under CAR, so both references average the same channel set.

## EEG source and spectra
These are as in round 1 and re-extracted from the raw files, which are re-downloaded by HTTP range request and deleted after extraction.
- **Source:** the 5-min eyes-open `preExperimentRest`, recorded before any reaching (the round-1 primary).
- **Windows:** 0.5 Hz high-pass (4th-order Butterworth, zero-phase); 2-s Hann windows, 1-s step, 0.5 Hz bins.
- **Window rejection:** the round-1 rule, computed once per subject and applied identically to both references.
- **Bad channels:** the round-1 rule. Bad channels are excluded from all means and from the CAR.
- **Also extracted:** block-1 trial-baseline segments (trials 1–50, 5-s "do nothing" phase) under both references.
  - Welch: 2-s Hann, 1-s step (0.5 Hz bins).
  - Trial rejection: robust |z| > 3 of broadband log power (round-1 rule).
  - Reported as a secondary EEG source.

## Predictor (primary)
- **Measure:** absolute log10 power at 7–12 Hz. Mean power over the inclusive 0.5 Hz bins, then log10, per channel. No baseline correction, no relative power.
- **PRIMARY:** `alpha_all_mastoid`, the mean of the per-channel log10 7–12 Hz power over all good scalp channels except TP9/TP10, under linked mastoids.
- **Also reported:**
  - `alpha_F3_mastoid` (F3, the 2012 maximum site);
  - `alpha_frontal_mastoid` (AF3, AF4, F3, F1, Fz, F2, F4);
  - the same three under CAR (`alpha_all_car`, etc.).

## Outcome (unchanged from round 1)
- `lr_log` = per-subject OLS slope r in performance = a + r·ln(trial), trials 1–100 (blocks 1–2, unweighted). Performance = −ln NARJ, recomputed from the trajectories.
- Trimming: the paper's 3-SD trial trim, and invalid/false-start trials or those over 10 s are dropped.
- `init_perf` = the mean performance over trials 1–10 (after the same trimming).

## Test (primary)
- **Primary:** the partial Pearson correlation of `alpha_all_mastoid` with `lr_log`, controlling for `init_perf`.
  - p from t with n − 3 df.
  - 95% percentile bootstrap CI, 10,000 subject resamples (the partial r is recomputed in each).
- **Also reported:** the simple Pearson r (with bootstrap CI) and Spearman ρ.
- **Verdict:** REPLICATED if the partial r > 0 and p < .05; otherwise NOT REPLICATED. Use INCONCLUSIVE only if the data could not be processed.
- **Sample:** all 34 subjects, no outlier exclusion. As in round 1, a robust-z |z| > 3 exclusion is a sensitivity check only.
- **Same partial + simple tests are reported for:** F3, frontal ROI, the CAR versions, and the block-1 trial-baseline versions. These are secondary and not corrected; they are reported in full, whatever the result.

## Exploratory (labelled as such)
- **FOOOF 1.1** on the linked-mastoid pre-rest spectra, per channel.
  - Settings: 2–40 Hz, fixed aperiodic, peak_width_limits [2, 8], max_n_peaks 6, min_peak_height 0.05, as in the reference implementation `eeg_replication_wang/code/06_fooof.py`.
  - Parameters: aperiodic offset, exponent, aperiodic power at 10 Hz, and periodic alpha (mean flattened 8–12 Hz).
  - Each parameter is averaged over all good channels (excluding TP9/TP10), and also taken at F3.
  - Each is correlated with `lr_log`, simple and partial on `init_perf`.
- **Whole-scalp map** of r (simple and partial) at 7–12 Hz under linked mastoids, with BH-FDR and a max-|r| permutation test (5,000 permutations).
- **Robustness:** 8–12 Hz instead of 7–12; the pre-rest vs post-rest pattern (descriptive).
