# Pre-registration: Wang, Zhang, Karrenbach, Ding & He (2026) KiltHub dataset (doi 10.1184/R1/32293995)

**Written: 2026-10-07, 13:00 MDT.** No EEG-vs-learning association has been computed before this was written.

**What I had seen when I wrote this:**
- File structure, metadata and trialInfo tables.
- Group × session mean PVC tables (`code/00_behaviour.py`).
- An EEG-only subject-identity check (`code/05_identity_wang.py`), which uses no behaviour.
- About 70% of files had been extracted; extraction of the session ≥3 files was still running.

**PI addendum (COMMON_SPEC rule 7).** The addendum (absolute power, no baseline correction) arrived before this file was written. The primary predictor below is absolute log10 power. Relative power appears only in the exploratory list.

## Data facts that drive the design (all verified from the files)

### Files
- 1,563 run-level MATLAB v7.3 files, 64.8 GB in total, in 4 zips.
- Each zip member is fetched by HTTP range request, features are extracted, and the raw file is deleted.
- 39 subject folders:
  - BCI2000Control: 8
  - EEGNetControl: 8
  - JointLearning: 15
  - TactileControl: 8
- Subject IDs restart at S001 within each group.
- 62 channels (Neuroscan 10-10 labels, incl. CB1/CB2), 1000 Hz, raw (unfiltered, with DC offsets).

### Trial segmentation
- Trials are released segmented to the **feedback / MI period only**:
  - BCI2000-style runs: one cell per trial, 440–6040 samples, starting at feedback onset. The gap between trials is 4 s = 2 s ITI + 2 s cue, and it is NOT released.
  - EEGNet-style runs: fixed 5000 samples from MI/feedback onset. About 7–9 s per trial (ITI and cue) is not released.
- **No ITI / pre-cue EEG exists in the release, and there is no rest recording.**

### Session structure (task labels taken from target codes, because meta.task_type is wrong for EEGNet sessions ≥3)
- **EEGNetControl / JointLearning / TactileControl:**
  - Each session has run01, a no-feedback calibration run (60 × 5 s MI trials), then runs 02–06 with feedback (30 trials each).
  - Sessions 1–2 are **1D** (left/right targets 0/1).
  - Sessions 3..N (N = 4, 6 or 8) are **2D** (targets 0–3, 64/32 trials), although meta says '1D'.
- **BCI2000Control:**
  - Sessions 1–2: BCI2000 LR cursor control, 6 feedback runs each.
  - Session 3: BCI2000 LR + UD.
  - Sessions 4–6: BCI2000 2D.
  - Sessions 7–8 (3 subjects only): EEGNet runs. Session 7 has LR targets and session 8 is 2D.
- **run0:** a 25-trial BCI2000 LR feedback screening run, present for every folder.

### Data-integrity findings (EEG only)
- EEGNetControl S003 and S007 have **byte-identical run0 EEG**.
- A spectral-fingerprint test matched each run0 against the same folder's session-1/2 EEG:
  - It identifies the right folder in 29/31 cases outside EEGNetControl. The two misses rank 2nd and 3rd.
  - It identifies the right folder in only **1/8** EEGNetControl cases.
  - So EEGNetControl run0 files are mislabelled or belong to other people.
- Session-1 vs session-2 EEG of the same folder self-match at 94%.
- No session data of one folder match another folder (max cross-folder similarity .59 vs. same-folder median .74).
- So there is no evidence that any person appears in two folders.

### The 31-vs-39 discrepancy
- 31 = 15 + 8 + 8 is exactly the three EEGNet-decoder groups.
- The BCI2000Control group (8 more people, with a different protocol and format) is the likely extra cohort.
- All 39 folders are analysed, with group as a covariate.

## PRIMARY TEST (one test, confirmatory)

### Predictor
Session-1 frontal alpha:
- **Source:** the **earliest session-1 run (sess01_run01)**, task EEG.
  - BCI2000Control: the first BCI2000 LR feedback run.
  - Other groups: the no-feedback MI calibration run.
- **Why not run0:** run0 is unusable as primary because its EEGNetControl files do not belong to the same people as the behaviour.
- **Window:** whole released trial (feedback/MI period; trials ≥1000 samples).
- **Pre-processing:**
  - Per trial: linear detrend, then 0.5 Hz zero-phase Butterworth high-pass.
  - CAR excluding CB1/CB2.
- **Spectrum:** Welch PSD (1 s Hann, 50% overlap, 1-Hz bins).
- **Rejection:** robust-z bad channels (>3) and bad trials (|z|>3) on log 1–40 Hz power, exactly as in the Stieger code.
- **Value:** trial-mean power per channel, then **absolute log10** of the 8–12 Hz mean (bins 8..12 inclusive), then the mean over good channels of {AF3, AF4, F3, F1, Fz, F2, F4}.
- **Deviation from Stieger:** the 2-s pre-cue ITI is not in the release. Using all samples with the same 1-s Welch estimator changes the precision of the estimate, not its definition.
- **Pooling columns:** `frontal_alpha_iti` / `frontal_delta_iti` are filled with the closest proxy: the first 2000 ms of each sess01_run01 trial (identical 2-s window length and estimator; delta 1–3 Hz as in Stieger). They are labelled as a proxy, not a true ITI.

### Outcome
- **Definition:** the per-subject OLS slope of **run-level PVC** = hits/(hits+misses) (aborts excluded, Stieger definition). It is computed over the **1D left/right feedback runs that every subject does: runs 02–06 of sessions 1 and 2** (10 runs; x = run ordinal 1..10, pp/run).
- **Why run-level and not session-level:** 31/39 subjects have only two 1D sessions, so a session-level 1D slope would be a 2-point difference.
- **Why run01 is excluded:** run01 is excluded from the slope in every group, so predictor and outcome never share data. For BCI2000Control it is the predictor run.
- **Validity:** a run counts if it has ≥5 decided (hit/miss) trials. A subject needs ≥6 valid runs.
- **Inclusion:** all folders with a valid predictor and outcome; n ≤ 39 expected.

### Test
- **Statistic:** Pearson r (two-tailed, α = .05) between predictor and slope.
- **Also reported:** a 10,000-resample bootstrap 95% CI and Spearman ρ.
- **Hypothesis:** r > 0.

### Verdict rule (as in Stieger)
- **REPLICATED:** r > 0 and p < .05.
- **NOT REPLICATED:** the 95% CI excludes r = .5 and p > .05.
- **INCONCLUSIVE:** otherwise.

### Required companion analyses (reported with the primary)
- **Regression:** z-slope ~ z-alpha + z-baseline + group (4-level categorical, BCI2000Control reference).
  - Baseline = PVC over session-1 runs 02–06.
- **Partial r with group removed:** both variables centred within group.
- **BCI2000Control-only r** (n = 8, the group most comparable to Stieger), plus the 3 EEGNet groups and each group separately. These are descriptive: power is very low at n = 8–15.

## SECONDARY / EXPLORATORY (labelled as such; no confirmatory status)

### Predictor variants
- Frontal delta (1–4 Hz; also 1–3 Hz, the Stieger definition).
- Posterior alpha {O1, Oz, O2, PO3, POz, PO4}.
- Mu {C3, Cz, C4}.
- Fz alpha.
- Alpha 7–13 Hz.
- First-2-s window (the ITI proxy).
- Recorded reference.
- **Alternative EEG sources:**
  - All session-1 runs.
  - run0, only for folders whose run0 passes the identity self-match.
- Relative alpha (alpha / 1–40 Hz). Exploratory only, per the PI addendum.

### Outcome variants
- Online accuracy (continuous, the dataset's `online_acc`) slope over the same runs.
- Session-level 1D difference (session 2 − session 1).
- Log-run slope.
- Last-minus-first, gain (last 2 − first 2 runs).
- **2D-phase session-level PVC slope** (sessions 3..N for EEGNet groups, 4..6 for BCI2000Control; ≥3 sessions). This is the longer-term learning the paper emphasises.
- Slope over all LR runs including BCI2000Control session 3.

### Whole-scalp and measurement checks
- **Channel map:** whole-scalp channel map of r (alpha, delta) with BH-FDR and a max-|r| permutation test (5,000 permutations).
- **Split-half reliability:**
  - Predictor: odd/even trials.
  - Slope: odd/even runs.
- **Power:** for r = .5 and r = .3 at the final n, and for r = .5 within BCI2000Control.

None of these can change the primary verdict.
