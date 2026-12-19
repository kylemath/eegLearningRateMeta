# Pre-registration: COG-BCI (Hinss et al. 2023) test of "session-1 frontal alpha predicts learning slope"

**Written: 2026-10-07 12:20 MDT**, before any EEG-vs-learning association was computed. Binding spec: `../COMMON_SPEC.md`.

What had been inspected when this was written:
- the file structure of the Zenodo record (7413650, v4) and the zips (via remote listing);
- the Database Notebook (task order, dates, notes);
- MATB behavioural logs of ~210 runs (distributions of the sub-task metrics, group means by session and level);
- one sample resting EEG file (sub-01, to confirm format and that a 10 Hz alpha peak is present).

No EEG feature had been related to any behavioural measure, and no per-subject slope had been computed.

## Verified design facts used here
- 29 subjects, 3 sessions. The Notebook dates show the sessions are not always exactly 7 days apart: S1 to S2 is 5–14 days; S1 to S3 is mostly about 14 days, but sub-09 = 20 d, sub-22 = 14 d with a 7 d S2, and **sub-29's S3 is 193 days after S1**.
- Each session records `RS_Beg_EC` and `RS_Beg_EO` (1 min each) before the tasks, and `RS_End_*` after them.
- MATB runs at three levels (Easy, Med, Diff), about 5 min each:
  - Easy = TRACK + SYSMON;
  - Med = + RESMAN;
  - Diff = + COMM, with harder tracking.
- The order of the 8 tasks (including the 3 MATB levels) is pseudorandomised per subject and per session, and is recorded in the Notebook. All 6 orders of the 3 MATB levels occur (11–18 times each across the 87 sessions). Mean serial position is similar across sessions and levels (4.2–5.1 of 8).
- EEG: 63 channels (64 minus Cz for sub-01..09) plus ECG, 500 Hz, BrainProducts actiCHamp.
- Behaviour logs:
  - **TRACK:** x/y cursor offset at 2 Hz.
  - **SYSMON:** [alarm id, RT] per event, 12 events/run. There is no explicit miss code and RTs reach 60 s. The alarm id is 0 for all events of sub-14 S3, which is a logging glitch.
  - **RESMAN:** tank A/B fuel level at 1 Hz.
  - **COMM:** 4 messages/run, logged either as a MATLAB table (Target/Reacted/Correct) or, for sub-17..24, as an event array.
  - **No communications RT is logged.**

## PRIMARY TEST (one confirmatory test)
**Predictor:** session-1 `RS_Beg_EC` (pre-task, eyes-closed rest), frontal alpha.
- Preprocessing:
  - drop ECG;
  - 0.5 Hz zero-phase high-pass (4th-order Butterworth);
  - common average reference over good channels.
- Bad channels are flat (SD < 0.1 µV) or have |robust z| > 3 of log broadband variance. They are excluded from the CAR and from the ROI.
- PSD: non-overlapping 2-s epochs; Welch on each epoch (1 s Hann window, 50% overlap, 1 Hz bins). Reject epochs with |robust z| > 3 of mean log 1–40 Hz power over good channels.
- Average power over the kept epochs, log10 of the 8–12 Hz band mean per channel, then average over the available frontal ROI channels {AF3, AF4, F3, F1, Fz, F2, F4}. All 7 exist in this montage.

**Outcome:** per-subject OLS slope of the MATB composite on session index (1, 2, 3).
1. **Per-run components**, signed so that higher = better:
   - TRACK: mean Euclidean distance of the cursor from centre (negated).
   - SYSMON accuracy: the proportion of events answered within 10 s (the MATB-II default timeout).
   - SYSMON RT: the median RT of answered events (≤ 10 s), negated.
   - RESMAN: mean |level − 2500| over tanks A and B and samples, negated.
   - COMM accuracy: the proportion of correct messages. A target counts as correct if the right radio was tuned to the right frequency. A non-target counts as correct if there was no response.
2. **Standardise.** Z-score each component within MATB level, across all subject-sessions. Within-level z-scoring is needed because the sub-task mix and tracking difficulty differ by level.
3. **Level composite** = mean of the available z-components:
   - Easy: 3 (TRACK, SYSMON accuracy, SYSMON RT);
   - Med: 4 (adds RESMAN);
   - Diff: 5 (adds COMM accuracy).
4. **Primary session composite** = mean of the Med and Diff level composites. I chose the harder levels because they are the most Space-Fortress-like multitask and are least affected by ceiling effects (Easy SYSMON accuracy is about 0.99).
5. **Slope** = OLS slope over sessions 1..3, in composite-z units per session. With 3 equally spaced points this equals (S3 − S1)/2. That is a stated limitation.

**Order handling:** the MATB level order is pseudorandomised within each session and differs across sessions. The primary composite is not adjusted, because order is randomised and roughly balanced. Order is handled in two places:
- a pre-specified covariate in the regression (below);
- an order-adjusted sensitivity analysis. Each component is residualised (within level) on the run's serial position in the session (1–8) and on the number of MATB runs already done that session (0–2), using OLS with subject fixed effects. The composite and slope are then rebuilt from the residualised components.

**Inclusion:**
- the subject has a usable session-1 `RS_Beg_EC` (≥ 15 clean 2-s epochs);
- a primary composite exists in all 3 sessions.

A session with a missing component still gets a composite from the remaining components.

**Test:**
- Pearson r between predictor and slope, two-sided;
- 95% percentile bootstrap CI with 10,000 resamples (seed 2012);
- Spearman ρ.

**Verdict rule** (same as the Stieger team), with the hypothesised direction r > 0:
- **REPLICATED** if r > 0 and p < .05.
- **NOT REPLICATED** if p ≥ .05 and the bootstrap CI excludes r = .5 (upper bound < .5), or if r < 0 with p < .05.
- **INCONCLUSIVE** otherwise.

**Required regression (standardised):** slope ~ frontal alpha + baseline (session-1 primary composite) + design covariates. The design covariates are:
- the mean serial position of the Med and Diff runs across the 3 sessions, as an order covariate;
- the change in that mean position from S1 to S3;
- whether Cz is missing (sub ≤ 9; a montage/batch indicator).

## EXPLORATORY (labelled as such; no correction unless stated)
1. **Other bands and sites**, all from session-1 `RS_Beg_EC`, CAR:
   - frontal delta (1–4 Hz);
   - frontal alpha 7–13 Hz;
   - posterior alpha {O1, Oz, O2, PO3, POz, PO4};
   - central mu {C3, Cz, C4}, using the available channels (C3/C4 only for sub-01..09).
2. **Alternative EEG sources:**
   - session-1 `RS_Beg_EO` (eyes open);
   - session-1 MATB task EEG (whole 5-min runs, same pipeline), for Med+Diff averaged and per level (Easy/Med/Diff);
   - recorded (non-CAR) reference.
3. **Alternative outcomes:**
   - all-levels composite (Easy+Med+Diff);
   - per-level composites;
   - each component separately (slope of the raw signed z-component);
   - log-index slope (on log 1, 2, 3);
   - last-minus-first (S3 − S1);
   - gain = mean(S2, S3) − S1;
   - slope on days since S1;
   - order-adjusted composite;
   - excluding sub-29 (S3 at 193 days).
4. **Whole-scalp map:** Pearson r of channel log alpha (and delta) with slope, BH-FDR across channels, plus a max-|r| permutation test (5,000 permutations).
5. **Reliability:**
   - split-half (odd/even epochs, Spearman-Brown) of session-1 EC frontal alpha;
   - test-retest of EC frontal alpha across S1/S2/S3;
   - parallel-forms reliability of the slope (Med-level slope vs Diff-level slope, Spearman-Brown);
   - cross-level agreement of session composites.
6. **Power** at n = available for r = .5 and r = .3, and the minimum detectable effect at 80% power.
7. **Baseline relations:**
   - alpha vs session-1 composite;
   - alpha vs mean composite;
   - baseline vs slope, which is expected to be negative (regression to the mean and ceiling).

## Known limitations, stated in advance
- Only 3 time points, so the slope reduces to S3 − S1 and has low reliability.
- Practice is confounded with session order, and with the order of levels within a session (handled as above).
- The sessions are a week apart, so this measures retention plus practice, not within-session acquisition as in the 2012 study.
- The MATB "learning" is short: about 15 min of MATB per session.

## Amendment (2026-10-07 12:43 MDT), on a PI spec addendum relayed by the coordinator
This was added before any EEG-vs-learning association had been computed.

The PI clarified that the primary predictor must be **absolute** log10 band power. It must not be baseline-corrected (dB, ERD or % change) and must not be relative power.

- **Primary predictor:** unchanged, because it already complies. It is absolute log10 Welch 8–12 Hz power (µV²/Hz), averaged over the frontal ROI after average referencing, with no baseline correction and no normalisation.
- **Source files:** the COG-BCI .set files are continuous recordings and are not baseline-corrected. They keep the ECG channel and have broadband SD of about 50 µV, so no other "raw" files are needed.
- **New exploratory analysis:** relative frontal alpha (8–12 Hz power / 1–40 Hz power, log10) is added.
