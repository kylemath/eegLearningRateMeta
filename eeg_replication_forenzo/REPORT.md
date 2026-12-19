> Saved by the main session verbatim from the Forenzo-2023 team's hand-back (subagents cannot write report files).

**Verdict: NOT REPLICATED** under the pre-registered rule (p > .05 and the 95% CI excludes r = .5). The data are weak, though. With n = 25 the CI's upper end (.42) only just misses .5, and subjects barely learned over the 5 days.

### Primary test
- **Pre-registration:** `PREREG.md` was written 2026-10-07 12:04 MDT, before any EEG-vs-learning association was computed.
- **PI addendum:** Amendment 1 (absolute power) was added at 12:39, also before any association. The registered predictor already met it: absolute log10 power from raw, uncorrected EEG.
- **Predictor:** day-1 frontal alpha, defined as in the Stieger pipeline:
  - absolute log10 Welch power at 8–12 Hz, 1 s Hann windows, 1 Hz bins;
  - 0.5 Hz high-pass, common average reference excluding CB1/CB2;
  - Stieger's robust-z rejection of bad channels and trials;
  - averaged over AF3, AF4, F3, F1, FZ, F2, F4;
  - taken from the 1 s blank pre-cue gap between trials, in all 18 day-1 runs (about 450 trials).
- **Outcome:** each subject's learning slope in PVC points per day over days 1–5, fitted within condition (separate intercept for each of the 11 conditions).
- **Result:**
  - Pearson **r = +0.061**, 95% bootstrap CI **[−0.286, +0.419]** (10,000 resamples), **p = .77, n = 25**.
  - Spearman ρ = .02 (p = .91). The Fisher CI is [−.34, .45].
  - Regression adding baseline (day-1) PVC: β_alpha = .05, p = .84.
  - Dropping the one subject with extreme alpha gives r = .12, p = .58.

### Dataset as verified
- **Source:** KiltHub/figshare article **23677098**, CC BY 4.0. It has 25 subject zips (94.2 GB) plus README.txt. All 25 subjects and all 2,025 runs were processed by streaming each zip and deleting it after extraction. Extracted features are 2.0 GB in `feats/`.
- **Design (confirmed in the files):**
  - 25 subjects, 5 sessions on 5 days.
  - Runs per day: 18 / 18 / 15 / 15 / 15. 2,019 runs have 25 trials and 6 have 24.
  - Days 1–2: left-right and up-down tasks, each with MI, OSA and MI+OSA. Days 3–5: 2D tasks with MI, OSA, MI+OSA, MI/OSA and OSA/MI.
  - The file "Session" number counts per axis, so 2D sessions 1–3 are days 3–5.
  - Outcome codes are 1 hit, 0 abort, −1 miss.
- **EEG:** 64 labelled channels at 1000 Hz, plus 4 unlabelled extra channels. Dropping M1/M2 gives exactly Stieger's 62-channel montage. The recording reference is between CZ and CPZ. There is no rest recording and no artifact flags.
- **Trial timing:**
  - The event latency marks feedback onset.
  - I checked this with horizontal eye movements: saccades to the target start about 1.7 s before it. So the target appears 2 s before the latency, preceded by a 1 s blank inter-trial gap.
- **Prior BCI experience:**
  - The paper reports 19 naive and 6 experienced subjects, but gives no per-subject labels.
  - The supplement is behind a download challenge I could not get past, so this covariate was impossible.
- **Day-1 task order:** fixed for all subjects according to the paper, but the order itself is not stated anywhere I could find.

### Key exploratory results
These are uncorrected, out of about 60 tests.
- **Other alpha measures (all null):**
  - frontal alpha 7–13 Hz: r = .12
  - FZ alone: .04
  - posterior alpha: −.05
  - central mu: −.01
  - 2 s window before the cue: .09
  - target-period window: .14
  - raw reference: .18
  - first day-1 block only: .18
  - every alternative slope (mean of per-condition z-slopes, log-day, last minus first, gain, 2D-only, 1D-only, run-level): .04 to .18
- **Mixed-model (BLUP) slopes:** r = .35, p = .086. This is an artefact. The model's random intercept and random slope correlate +.48, so the BLUP slopes absorb each subject's overall performance level. Frontal alpha correlates .36 with mean PVC.
- **Frontal delta (1–4 Hz):** r = .37, p = .07; FZ delta r = .43, p = .03; delta vs the 2D-only slope r = .40, p = .046. Two subjects drive this: without them r = .06. It also has the opposite sign to Stieger's delta.
- **Channel map:** nothing survives correction. Alpha has a minimum FDR q of 1.0; delta has a minimum q of .19 and a max-permutation p of .11.
- **One condition:** LR MI+OSA slope r = .52 (p = .007), out of 11 per-condition tests, so likely chance.

### Measurement checks
- **Group learning is essentially absent:** mean slope +0.42 points/day, p = .50. The 1D day-2 minus day-1 change is +2.0 (p = .10). The 2D slope is −0.07.
- **Predictor reliability:** split-half .99.
- **Slope reliability:**
  - Odd vs even trials: .84 (this only reflects sampling noise).
  - Random halves of the conditions: .47.
  - Slope in the 1D phase vs the 2D phase: r = .07.
- **Power at n = 25:** 73% for r = .5 and 31% for r = .3. The smallest effect detectable with 80% power is r = .54.

### Deviations and caveats
- **Task EEG only, and a shorter window.** There is no rest recording, and the blank pre-cue gap is 1 s here versus 2 s in Stieger. Each trial's spectrum is therefore one 1 s window. The 2 s variant is in the subject table as `frontal_alpha_pre2s`.
- **My own bad-channel rule.** The dataset has no noise flags, so I used a robust-z rule on each run's variance to drop noisy channels from the average reference. High-pass filtering was applied to each continuous run rather than per trial.
- **The slope includes day 1, the predictor day.** This is unavoidable because the 1D tasks only occur on days 1–2. The 2D-only slope, which does not overlap, gave r = .04.
- **Weak outcome.** n is small, there is no group learning, the 1D tasks hit ceiling for several subjects, and the task switches from 1D to 2D on day 3.
- **Alpha is also the BCI control signal** in this task (central and parietal sites, not frontal).
- **Units:** absolute log-power is in µV units. Use within-dataset z-scores when pooling.
- **Delta definitions:** `frontal_delta` and `frontal_delta_iti` are 1–4 Hz, per the spec. `frontal_delta13_iti` is 1–3 Hz, which is Stieger's definition.

### Process incident
Another team's `pkill -f 01_extract.py` killed my extractor once, at about 12:19. The orphaned worker processes then wrote concurrently into the partial zips for Subjects 05–08. I stopped them by PID, deleted those four zips by explicit path, and re-ran from a clean state. Afterwards I checked all 25 feature files: 81 runs each, the right axis/session counts, finite spectra and correct subject IDs.

### Files
All are in `/Users/kylemathewson/eegLearn/eeg_replication_forenzo/`:
- `PREREG.md`, `REPORT.md`
- `code/01_extract.py`, `code/02_analyze.py`, `code/03_checks.py`
- `results/subject_table.csv` — the required columns plus `frontal_alpha_iti`, `frontal_delta_iti`, `frontal_delta13_iti`, `frontal_alpha_pre2s`, the alternative slopes, `n_cells` and `n_trials`
- `results/subject_table_full.csv`, `correlations.csv`, `regressions.json`, `chanmap_alpha.csv`, `chanmap_delta.csv`, `run_table.csv`, `cell_pvc.csv`, `analysis_stdout.txt`, `checks_stdout.txt`
- `figures/primary_scatter.png`, `figures/channel_map.png`, `figures/learning_curves.png`
- `feats/` (git-ignored), `.gitignore`, `art.json`, `README.txt`, `extract.log`
- `data/` is empty.
