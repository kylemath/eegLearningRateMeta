# Does baseline EEG alpha predict learning slope? Test of Mathewson et al. 2012 in the Stieger, Engel & He 2021 BCI dataset

**Verdict: NOT REPLICATED (primary test null, precise).** Pre-registered primary test (`PREREG.md`, written before any outcome was inspected):
session-1 frontal alpha vs. BCI learning slope, r = +0.04, 95% bootstrap CI [-0.15, +0.23], p = .77, n = 62 (Spearman rho = .07, p = .58).
The CI excludes the original magnitude (r ~ .5). No exploratory analysis, alternative choice, or whole-scalp map showed a reliable relation.

## Data
- Stieger, Engel & He, figshare article **13123148** (https://doi.org/10.6084/m9.figshare.13123148; note the "10.6084/m9.figshare.14153504" DOI in the Sci Data paper is only the machine-readable metadata record). 599 files, **377 GB** (598 session .mat files of ~0.6 GB, MATLAB v5/v7 format, + README.pdf). Files listed via `api.figshare.com/v2/articles/13123148`, downloaded from `ndownloader.figshare.com/files/<id>`.
- **All 62 subjects, all 598 sessions** were downloaded and processed (streamed: each file downloaded, features extracted, raw deleted; features kept in `feats/`, 9.5 GB, git-ignored). Total download ~377 GB.
- Structure: 62 EEG channels (Neuroscan 10-10 incl. FPZ, CB1, CB2, no mastoid), 1000 Hz, recorded reference not documented. Each session = 450 trials = 3 BCI tasks x 150 trials (LR, UD, 2D) in 18 runs. Trial = 2 s inter-trial interval (ITI), 2 s target cue, feedback (up to 6.04 s), 1 s post. TrialData has result (1 hit / 0 miss / NaN timeout), artifact flag, etc. Session 1 = baseline BCI session ~8 weeks before the main training; MBSR mindfulness group (n=33) vs control (n=29) in between; sessions 2-7 or 2-11 are training (41 subjects x 10 training sessions, 21 x 6). Session 1 is a full BCI session (no eyes-closed resting recording exists anywhere in the dataset).
- Group learning is real: mean PVC (percent valid correct) rose from 55.4% (session 1) to 69.2% (session 11); mean slope 0.63 pp/session (p = .008), SD 1.8.

## Methods (code: `code/01_extract.py`, `02_analyze.py`, `03_checks.py`)
- Predictor (session 1 only): per trial, 0.5 Hz high-pass (zero-phase Butterworth), Welch PSD (1 s Hann, 50% overlap, 1 Hz bins) of the 2 s ITI (pre-cue baseline); common-average reference excluding CB1/CB2 and the dataset-flagged noise channels; artifact-flagged trials removed; additionally bad channels (robust z > 3 in broadband power) and bad trials (robust z > 3) removed; power averaged over trials, then log10, then averaged over ROI. Frontal ROI = AF3, AF4, F3, F1, FZ, F2, F4. Alpha 8-12 Hz, delta 1-3 Hz. Split-half (odd/even trial) reliability of frontal alpha = .94.
- Outcome: per session PVC = hits/(hits+misses), timeouts and artifact trials excluded, averaged over 3 tasks; within-subject OLS slope across training sessions 2..N (pp/session). Because session 1 is the predictor session, the predictor and outcome share no data. (Slope over 1..N, log-session slope, last2-minus-first2 difference, and per-task slopes were run as sensitivity.)
- Statistics: Pearson (primary), Spearman, bootstrap CI (5000 resamples in the table; PREREG said 10000, immaterial), OLS with standardized variables controlling baseline PVC, MBSR group, age; channel-wise Pearson map with BH-FDR and max-r permutation (5000).

## Results
Primary: r = .037 [-.153, .231], p = .774, n = 62 (`results/correlations.csv`, `figures/primary_scatter.png`).

Exploratory (none significant at p < .05 uncorrected unless noted; no multiple-comparison correction applied to this table, so the one nominal hit should be read as chance-level):
| analysis | r | p |
|---|---|---|
| frontal delta vs slope | -.05 | .69 |
| posterior alpha | -.03 | .85 |
| sensorimotor mu (C3,C1,CZ,C2,C4,CP3,CPZ,CP4) alpha | -.09 | .49 |
| FZ alpha | .03 | .85 |
| frontal alpha vs log-slope / last-first diff | -.03 / -.07 | .85 / .60 |
| frontal alpha, slope over sessions 1..N | -.00 | .98 |
| frontal alpha, per-task slope LR / UD / 2D | .12 / -.08 / .06 | .38 / .56 / .62 |
| frontal alpha, target window (0-2 s) or raw reference | -.02 to -.06 | >.6 |
| frontal alpha, 7-13 Hz | .05 | .72 |
| frontal alpha, MBSR only (n=33) / control only (n=29) | -.01 / .06 | .94 / .76 |
| frontal delta, target window | -.20 (Spearman -.21/-.25 depending on ref) | .13 (rho p=.05-.11) |
| baseline PVC vs slope | -.21 | .10 |

Regression (standardized): slope ~ frontal alpha + baseline PVC: beta_alpha = .06 [-.20, .31], p = .65; baseline beta = -.22, p = .10 (regression to the mean); R2 = .05. Adding MBSR group and age: beta_alpha = .10, p = .48. Delta + baseline: beta_delta = -.05, p = .70. Alpha and delta together: neither significant.
Channel map (`figures/channel_map.png`): alpha max |r| = .14, FDR min q ~ 1.0, max-permutation min p = .90; delta max |r| = .26, FDR min q = .62, max-perm min p = .42. Nothing survives correction. A weak, non-significant positive pocket over right frontal sites appears in both alpha and delta maps (uncorrected, descriptive only).

## Power and measurement checks (`results/checks_stdout.txt`)
- n = 62 gives 80% power to detect |r| >= .35 and ~99% power for r = .5, so the null is informative against the original effect size (not against effects of r < .3).
- Slope reliability (odd vs even training sessions, Spearman-Brown) = .57; this caps the observable correlation near r ~ .75 but does not explain a near-zero r. Predictor reliability is high (.97).
- Sanity: posterior log alpha > frontal, frontal-posterior r = .66, as expected physiologically.

## Caveats (why this is not a perfect replication)
- Different task/learning: motor-imagery BCI cursor control (slow, ~weeks-scale, 6-10 sessions, 60 min each) vs. 2012's video game learning over a few hours; alpha/mu is the controlled signal itself in this task, which may change the role of baseline alpha. The outcome (PVC across weeks, with a mindfulness intervention in between for half of the sample) is noisy and heterogeneous.
- No true resting baseline: the ITI (2 s, between trials, after 1 s of post-trial feedback) is a task-embedded baseline, and session 1 occurred ~8 weeks before the rest. Eyes open, with visual stimulation.
- Original used a different sample (young adults, Fz focus, different learning metric), different reference/hardware. Reference of this dataset is undocumented; CAR and raw reference gave the same answer.
- Learning slopes are noisy (reliability .57) and show a ceiling/regression effect with baseline.
- One undetected small effect (|r| < .3) cannot be ruled out; nominal "delta, target window" correlations around -.2 are opposite in sign to the original and uncorrected.
- Orientation of sessions: first training session (session 2) was 8 weeks after session 1; an alternative (predictors from session 2 itself, slope across 3..N) was not run.

## Files
`PREREG.md`, `REPORT.md`, `code/`, `results/` (correlations.csv, regressions.json, chanmap_alpha.csv, chanmap_delta.csv, session_pvc.csv, subject_table_primary.csv, checks_stdout.txt), `figures/` (primary_scatter.png, channel_map.png, learning_curves.png), `feats/` (extracted features, git-ignored), `art.json` (figshare file listing), `extract.log`/`extract2.log`.
Environment: venv at /private/tmp/claude-501/venv (mne, scipy, statsmodels, pandas, matplotlib). Run order: `python code/01_extract.py 14` then 02, 03.
