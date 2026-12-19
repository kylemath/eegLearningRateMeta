# Pre-registration: surgical-training (FLS) test of "first-session alpha predicts learning slope"

Written: 2026-10-07, 12:04 MDT (file mtime is authoritative), BEFORE any EEG feature was computed and before any EEG-vs-learning association was looked at.

What had been inspected when this was written (allowed by COMMON_SPEC rule 1):
- File structure of PhysioNet `eeg-eye-gaze-for-fls-tasks` 1.0.0 (315 EDF files, `participant_task_try.edf`), EDF headers (channel names, durations), the dataset description page, and the related paper (Shafiei et al. 2023, Surg Endosc, PMC10615961).
- The distributions of `PerformanceScores.csv` (scores per subject, task, attempt). No EEG power was computed.

## Dataset facts that drive the design
- 25 participants. Three FLS box-trainer tasks: 1 = peg transfer (GOALS score, range 5-25); 2 = pattern cut (GOALS, 5-25); 3 = intracorporeal suturing (OSATS, 8-40). One expert-rated score per attempt.
- Most participants did 5 attempts per task. Five participants (IDs 6, 7, 11, 12, 22) did only 2 attempts of each task, and a few have 2-4 attempts in a task.
- EEG: AntNeuro 128-channel cap, 124 EEG + 2 bipolar EOG channels in the files, 500 Hz, recorded against CPz. Each EDF covers one attempt (about 1-10 min of task performance). **There is no rest recording**, so eeg_source = "task".
- EDF header dates and times look de-identified (the same date for every file, with times that look like export times). The task order within the visit and whether all attempts were in a single visit **cannot be verified from the files**. The paper describes a single data-collection session per participant performing each task five times ("expert surgeons only completed them twice"). I will report the header dates and times but will not treat them as recording times.
- **Data-integrity issue found in `PerformanceScores.csv` (behaviour only, before any EEG).** For 112 rows (participants 1 and 14-21), the `EEG File Name` column disagrees with the `Subject ID / Task ID / Try / Eye File Name` columns: those columns are shifted by 1-2 rows relative to the `EEG File Name` and `Performance` columns.
  - Evidence that `Performance` belongs with `EEG File Name`:
    - keyed by EEG file name, 0 of 315 scores fall outside the task's score range; keyed by the Task ID column, 8 scores do (e.g. a 27.5 on the 5-25 pattern-cut scale);
    - keyed by EEG file name, no consecutive-attempt jump exceeds 10 points; keyed by the Task ID column, 10 do (e.g. suturing 39 -> 10);
    - the set of keys built from the EEG file names matches the EEG files that actually exist (RECORDS). The Task ID keys name two files that do not exist (14_3_5, 18_3_5) and miss two that do (21_3_4, 21_3_5).
  - **Decision:** subject, task and attempt are taken from the EEG file name (one typo, `9_1_51` -> `9_1_5`). Demographics (age, sex) are taken per subject from rows whose columns agree. This decision was made on behaviour alone.
- **Experience** is not in the dataset files. Shafiei et al. 2023 Table 1 gives, per "Participant 1-25": RAS hours, laparoscopic cases, years of clinical practice, years of laparoscopic training, and level (11 pre-med students, 2 residents, 6 fellows, 6 faculty).
  - I will assume that the paper's participant number equals the dataset Subject ID. This is **not verifiable**, and there are signs it may be imperfect: dataset subject 9 is 24 years old but is listed as "Faculty" with 10 years of practice, and the subjects who did only 2 attempts are not all faculty.
  - Because of this, experience is used only as a covariate, as log10(1 + RAS hours), and the "level" category is used only in sensitivity analyses.

## PRIMARY TEST (one confirmatory test)
- **Predictor (frontal alpha, first attempts, task EEG).**
  - For each subject, take the **attempt-1 recording of each task** (try 1 of tasks 1, 2 and 3, whichever exist).
  - Preprocessing:
    - drop the two EOG channels;
    - add back CPz as a zero reference channel;
    - 0.5 Hz high-pass (4th-order zero-phase Butterworth);
    - mark bad channels (flat, or robust z > 3 of median log broadband 1-40 Hz power across channels) and exclude them;
    - average reference over the remaining EEG channels;
    - cut non-overlapping 2 s epochs and compute a Welch PSD for each (1 s Hann window, 50% overlap, 1 Hz bins);
    - reject epochs with |robust z| > 3 of mean log broadband power;
    - average power over epochs, then take log10;
    - average 8-12 Hz power per channel, then average log power over the frontal ROI {AF3, AF4, F3, F1, Fz, F2, F4} (all present in this montage; bad channels skipped).
  - **The subject predictor is the mean of this value across the subject's available attempt-1 recordings (tasks 1-3).**
  - Rationale: the task order is not recorded, so "the first attempt averaged across tasks" is used rather than "the first attempt of the first task". All three first attempts precede any repetition of that task.
- **Outcome.**
  - For each task with **at least 3 attempts**: OLS slope of score on attempt number (the attempt number as given, e.g. 1, 2, 4, 5, 6 if attempt 3 is missing).
  - Z-score each task's slopes across the subjects contributing to that task.
  - The **subject outcome is the mean of that subject's available task-wise z-slopes**.
  - Inclusion: at least one task with at least 3 attempts, and at least one usable attempt-1 EEG file. Expected n is about 20; the 2-attempt-only participants are excluded.
- **Test:**
  - Pearson r (two-sided), with a 95% percentile bootstrap CI (10,000 resamples, seed 2012);
  - Spearman rho is also reported.
  - Hypothesised direction: positive.
- **Verdict rule (same as the Stieger team):**
  - **REPLICATED** if r > 0 and p < .05;
  - **NOT REPLICATED** if p > .05 and the 95% CI excludes r = .5;
  - otherwise **INCONCLUSIVE**.
- **Required regression:** standardized OLS of slope on frontal alpha + baseline performance, then adding experience (log10(1 + RAS hours)), then also adding age.
  - Baseline performance is the mean over the subject's tasks of the within-task z-scored attempt-1 score; it also stands in for the ceiling or headroom.

## Ceiling handling (pre-specified)
- Baseline performance is in the required regression (above).
- Exploratory: a headroom-normalised gain, (last - first) / (max_possible - first), averaged over tasks after within-task z-scoring.
- Report the number of subject-tasks whose first attempt is at least 90% of the scale maximum.

## EXPLORATORY (labelled as such; no confirmatory status)
1. Other predictors: frontal delta (1-4 Hz); posterior alpha {O1, O2, PO3, POz, PO4} (this montage has no Oz); central mu {C3, Cz, C4}; frontal alpha 7-13 Hz; Fz alone.
2. Alternative predictor source: the peg-transfer (task 1) attempt-1 recording only. Peg transfer is the standard first FLS task and the most likely first recording.
3. Alternative outcomes:
   - slope on log(attempt);
   - last-minus-first gain;
   - headroom-normalised gain;
   - per-task slopes (alpha vs each task's raw slope);
   - inclusion of the 2-attempt subjects (their slope is the 2-point difference), giving n = 25;
   - slope of log completion time (EDF recording duration per attempt) as a second learning measure.
4. Covariate sensitivity:
   - experience level as a categorical variable (novice vs trained);
   - excluding subjects with any first-attempt score at or above 90% of max.
5. Whole-scalp channel map of r (alpha and delta) with BH-FDR over channels.
6. Reliability:
   - predictor split-half (odd vs even epochs, Spearman-Brown) and the cross-task consistency of the attempt-1 alpha;
   - outcome: inter-task correlation of z-slopes and Cronbach's alpha of the composite (with 5 attempts a within-task split-half slope is not meaningful).
7. Power for r = .5 and r = .3 at the obtained n.
8. **Secondary dataset (exploratory; done only if feasible):** PhysioNet `eeg-eye-gaze-data` 1.0.0 (da Vinci simulator, 27 tasks; each task done at least twice and repeated until a score of 70).
   - Predictor: frontal alpha from the attempt-1 recording of task 1, with the same pipeline (reference Cz is added back as a zero channel). Sensitivity: the mean over attempt 1 of tasks 1-3.
   - Outcome: try-2 minus try-1 score, z-scored within task, averaged over tasks. Only tries 1 and 2 are used, because every subject has them and the "repeat until 70" stopping rule makes later tries selective.
   - Only the files needed for the predictor are downloaded.

---
## AMENDMENT 1. Written 2026-10-07 at 12:07 MDT, after a predictor-only EEG quality check and BEFORE any EEG-vs-learning association was computed
Only the attempt-1 EDF files were inspected for this amendment: channel SDs, quantisation step and spectra. **No outcome was involved.**

**What the check found.** Signal scaling and preprocessing are inconsistent across files, so absolute power is not comparable between subjects. The evidence:
- All files label their units "mV". However, after a 0.5 Hz high-pass, the median channel SD of the same participant's three attempt-1 files can differ by 1-3 orders of magnitude. Examples: subject 14 has 4291, 108 and 60 µV; subject 18 has 2523, 2523 and 109746; subject 25 has 9957, (no resolvable channel) and 4063.
- Physiologically this is impossible within one cap and one visit.
- Two export "regimes" are visible:
  - Some files look low-pass filtered: 60-80 Hz power is 10^-2.3 to 10^-4.5 of 1-40 Hz power. Plausible SDs of 10-30 µV, but many channels are reduced to a few quantisation levels, i.e. removed.
  - Others look raw and DC-coupled: large offsets, SDs of 10^2-10^5 "µV", and strong broadband high-frequency power.
- The EDF physical range is set per channel from the data extremes with 16-bit resolution. In many files, small-amplitude channels are therefore represented by only 2-20 quantisation levels.

**Changes (made before any association was computed).**
1. **Channel QC, replacing the robust-z rule.**
   - A channel is "resolved" if its high-passed SD is more than 5 times its quantisation step (the smallest non-zero difference between sample values).
   - It is "good" if it is resolved and its SD lies within a factor of 5 (|log10| < 0.7) of the median SD of the resolved channels in that file.
   - The average reference uses the good channels only, plus CPz added back as a zero channel when that is consistent (CPz is treated as good).
2. **Primary predictor becomes RELATIVE frontal alpha.**
   - Per channel: log10(mean 8-12 Hz power / mean 1-40 Hz power), from the epoch-averaged PSD.
   - This is averaged over the good frontal ROI channels, then over the subject's attempt-1 files.
   - Reason: a per-file or per-channel gain cancels in this ratio, which is necessary because absolute power is confounded by the export scaling. The originally pre-registered **absolute** log10 8-12 Hz power is still computed and reported as a sensitivity analysis; it has no confirmatory status because of the scaling problem.
   - All the other bands and ROIs (delta, posterior alpha, mu, 7-13 Hz) also use the same relative definition (band power / 1-40 Hz power).
3. **ROI fallback.**
   - If none of the 7 canonical frontal channels is good in a file, the next-nearest frontal channels are used: {AFz, AFF1, AFF2, AFp3h, AFp4h, AFF5h, AFF6h, FFC1h, FFC2h, FFC3h, FFC4h, F5, F6}.
   - If none of those is good either, the file contributes no frontal value.
   - The number of channels used is recorded.
4. **Additional exploratory analyses.**
   - An export-regime indicator: "raw-like" if the median log10(P60-80 / P1-40) over good channels is > -2, else "filtered-like".
   - The primary correlation is repeated within the larger regime, and the regime is added as a covariate.
   - The spectral exponent (2-40 Hz) is reported as a data-quality descriptor.

The outcome definition, the inclusion rule, the test and the verdict rule are unchanged.
