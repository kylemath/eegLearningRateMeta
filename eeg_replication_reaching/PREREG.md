# Pre-registration: EEG-VML reaching dataset (Ozdenizci et al. 2019; Zenodo 1434949)

**Written: 2026-10-07 12:57 MDT.** No EEG-vs-learning association of any kind has been computed at this point.

What I had looked at before writing this:
- the file structure;
- the dataset README and the paper (arXiv 1907.09533);
- the extracted features (for QC only: spectra of S1, bad-channel lists);
- behaviour-only distributions for all 34 subjects (`code/02_analyze.py beh` → `results/behaviour_stdout.txt`, `figures/learning_curves.png`).

The PI addendum (COMMON_SPEC rule 7: the primary predictor must be absolute log10 power, not baseline-corrected or relative) arrived before this was written. The design below already complies.

## Data facts used for the design (verified)
- **Subjects.** 34 subjects, all male and right-handed, ages 19–44.
- **EEG.** 120 channels at 500 Hz, BrainAmp, recorded against a TPP9h reference.
- **Rest.** `preExperimentRest` and `postExperimentRest` are each 5 min (150,000 samples), eyes open, looking at a fixation cross.
- **Trials.** 250 trials in 5 blocks of 50, with a 1 kg wrist weight in blocks 3–4.
  - Each trial has these phases: a 5 s Trial Baseline ("do nothing", blank scene); Planning (2.5–4 s); Go (≤ 10 s); Reward (2 s).
  - A trial that is empty in all cells is invalid (a false start).
- **Score.** The on-screen 0–100 score is NOT stored.
  - The paper's NARJ is recomputed from the stored Go-phase 3D trajectories (960 Hz), as follows:
    1. take the speed magnitude of the per-sample position differences (in metres);
    2. difference it twice, rectify and average;
    3. multiply by T³ (movement duration, in s);
    4. take the natural log.
  - This reproduces the paper's scale: the median subject mean is −7.70, and the paper reports a cluster near −7.75.
- **Performance** = −NARJ (higher = smoother).
- **Group-level learning:**
  - The mean ln-trial slope over trials 1–100 is clearly > 0 (t = 5.7).
  - The odd/even-trial split-half reliability of that slope is .68 (Spearman-Brown .81).
  - Its correlation with baseline performance is r = −.63, which is regression to the mean / room-to-improve.

## PRIMARY TEST (one test)
**Predictor.** Frontal alpha, eeg_source = "rest". Computed as follows:
- Recording: the 5-min eyes-open `preExperimentRest`, which is the earliest EEG in the session and precedes all reaching.
- Filtering and reference: 0.5 Hz high-pass, then a common-average reference.
  - The CAR is taken over good channels only.
  - Bad channels are found from the pre-rest. A channel is bad if it is flat, has a robust-z of log SD > 5, has 95th-percentile |r| with the other channels < .4, or has extreme line noise.
- Windowing: 2-s Hann segments with a 1-s step; Welch average of periodograms (0.5 Hz bins).
- Window rejection: windows whose median broadband log power has a robust |z| > 3 are rejected, as are windows with a > 200 µV peak-to-peak on any good channel (unless that would remove > 50% of windows).
- Power: ABSOLUTE power, averaged over 8–12 Hz (inclusive bins) per channel, then log10.
- ROI: the mean over the good channels of {AF3, AF4, F3, F1, Fz, F2, F4}, all of which exist in this montage.
- No baseline correction and no relative power.

**Outcome.** Per subject, the OLS slope of trial performance (−ln NARJ) on ln(trial index) over trials 1–100 (blocks 1–2, unweighted).
- Excluded trials:
  - invalid / false-start trials;
  - trials with movement > 10 s;
  - trials whose NARJ is > 3 SD from that subject's mean over trials 1–100 (the paper's rule).
- Rationale:
  - The paper reports that learning is complete within these 100 trials, with a steep phase over about 10 trials and a plateau after about 40.
  - A linear-index slope would be dominated by the plateau, so a log-trial (power-law) slope is used. This deviates from COMMON_SPEC's linear "attempt index".
  - Blocks 1–2 are used rather than block 1 alone because the 100-trial window is the paper's learning window. The block-1 linear slope correlates .84 with it.
- unit_type = "attempt"; n_units = number of retained trials.

**Test.** Pearson r between predictor and slope.
- 95% bootstrap CI from 10,000 resamples; two-sided p; Spearman ρ also reported.
- Hypothesised direction: positive (Mathewson et al. 2012).
- All 34 subjects are included (inclusion requires ≥ 60 retained trials in 1–100 and a valid pre-rest; all qualify).
- No subject-outlier exclusion in the primary test. The paper's robust 3-SD rule is a sensitivity analysis only.

**Verdict rule.** As in the Stieger team's rule:
- REPLICATED if r > 0 and p < .05.
- NOT REPLICATED if p ≥ .05 and the 95% bootstrap CI excludes r = .5.
- Otherwise INCONCLUSIVE. This includes a significant negative r, and a null whose CI still includes .5.

**Also reported.** OLS (standardised) of slope ~ frontal alpha + baseline performance (mean of trials 1–10). Age is added as a further covariate. There are no group or condition factors in this dataset.

## EXPLORATORY (labelled as such; no confirmatory status; uncorrected unless stated)
- **Bands and ROIs from the pre-rest:**
  - frontal delta (1–4 Hz);
  - frontal alpha 7–13 Hz;
  - posterior alpha (O1, O2, PO3, POz, PO4; there is no Oz in the montage);
  - central mu (C3, Cz, C4);
  - single-electrode Fz.
- **Alternative EEG source.**
  - The block-1 Trial Baseline phase (5-s blank "do nothing" period, trials 1–50): per-trial Welch with 1-s Hann windows, 50% overlap, CAR, robust trial rejection; mean power, then log10. This is absolute power, not baseline-corrected.
  - The raw (TPP9h) reference of the pre-rest.
  - The post-experiment rest, which is descriptive only since it comes after learning.
- **Alternative outcomes:**
  - linear slope over block 1;
  - ln-trial slope over block 1;
  - linear slope over trials 1–100;
  - gain (mean of trials 81–100 minus mean of 1–10);
  - exponential fit amplitude and time constant;
  - slope over all 250 trials (ln-trial and linear) with a weighted-block dummy;
  - block-5 minus block-1 mean;
  - weight adaptation: the cost (first 10 trials of block 3 minus last 10 of block 2), the ln-trial slope within blocks 3–4, and the weight-dummy coefficient;
  - washout cost;
  - MEAN performance over trials 1–100. This is the paper's "skill" measure; it overlaps the paper's own analysis, which related rest-alpha networks to average skill, not slope.
- **Whole-scalp channel maps.** Pre-rest alpha and delta vs the primary slope, with BH-FDR over 120 channels and a 5000-permutation max-|r| correction.
- **Split-half reliability.** Predictor: odd vs even 2-s windows. Slope: odd vs even trials. Also pre- vs post-rest alpha. Power for r = .5 and r = .3 at n = 34.
- **Sensitivity.** Paper-style robust |z| > 3 subject exclusion.
