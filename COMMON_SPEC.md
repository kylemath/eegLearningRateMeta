# Common spec for all replication teams (written 2026-10-07, before any new data were seen)

**Hypothesis.** This replicates Mathewson, Maclin et al. (2012, Psychophysiology; Space Fortress). EEG alpha power recorded in the FIRST session of training predicts the later RATE (slope) of learning a difficult task. The original found r ≈ .5, and frontal sites were the strongest. Any first-session EEG counts (rest, eyes open, or during the task). A dedicated eyes-closed rest recording is not required.

The previous test is in `~/eegLearn/eeg_replication_stieger/`. Its result was not replicated: r = +.04, n = 62. Reuse its code and conventions where possible (`code/01_extract.py`, `02_analyze.py`, `03_checks.py`, `REPORT.md`, `PREREG.md`).

## Rules
1. **Pre-register.** Write `PREREG.md` in your folder BEFORE you look at any outcome-predictor relation.
   - You may inspect file structure and behaviour distributions first.
   - You may NOT compute any EEG-vs-learning association before PREREG.md is written.
   - Record the time it was written.
2. **Primary test**, unless the dataset makes it impossible; if so, justify any deviation in PREREG.md:
   - **Predictor:** session-1 frontal alpha, defined as follows.
     - log10 Welch power at 8–12 Hz.
     - Average-referenced.
     - Averaged over the frontal channels available. Preference order: AF3, AF4, F3, F1, Fz, F2, F4. Use the nearest equivalents on other montages, e.g. EGI/BioSemi.
     - Source: the earliest EEG in the first session. If a pre-task rest recording exists, use it as primary. Otherwise use task EEG (e.g. pre-cue/ITI segments, or the whole first block).
   - **Outcome:** the per-subject learning slope of the task performance measure over practice (OLS slope of performance on run/session/attempt index).
   - **Test:** Pearson r between predictor and slope, with a 95% bootstrap CI (10,000 resamples) and a two-sided p.
   - **Also report:**
     - Spearman ρ.
     - A regression of slope on the predictor plus baseline (first-block/session) performance, plus any design covariates (group/condition/experience).
3. **Exploratory**, labelled as such:
   - Frontal delta (1–4 Hz).
   - Posterior alpha (O1, Oz, O2, PO3, POz, PO4 or equivalents).
   - Central mu (C3, Cz, C4).
   - Alpha 7–13 Hz.
   - The alternative EEG source (rest vs task).
   - Alternative learning measures (log-index slope, last-minus-first, gain).
   - A whole-scalp channel map of r with BH-FDR.
   - Split-half reliability of the predictor and the slope.
   - Statistical power for r = .5 and r = .3.
4. **Data handling.**
   - Download only what is needed.
   - Where raw data are huge, stream: download, extract features, delete raw. Keep the extracted features (npz) in `feats/`.
   - Put raw/feats in a `.gitignore`.
   - Don't fill the disk. Check `df -h ~` before large downloads, and keep at least 200 GB free.
   - Do not create accounts or enter credentials. If something needs a login, stop and report it.
5. **Python.**
   - Use the venv at `/private/tmp/claude-501/venv` (mne, scipy, statsmodels, pandas, matplotlib, h5py).
   - pip install anything else into it (e.g. mat73, pymatreader, wfdb, moabb).
   - Use your scratchpad for throwaway files.
6. **Required outputs in your folder:**
   - `PREREG.md`, `REPORT.md`, `code/`, `results/`, `figures/`.
   - **REPORT.md** starts with a one-line verdict: REPLICATED / NOT REPLICATED / INCONCLUSIVE. It then gives:
     - the primary statistics;
     - the dataset description as you verified it;
     - the deviations from this spec;
     - the caveats.
   - **`results/subject_table.csv`** has ONE ROW PER SUBJECT with these exact columns (NaN if unavailable), plus any extra columns you like:
     ```
     dataset, subject, n_units, unit_type, slope, slope_z, baseline_perf, mean_perf,
     frontal_alpha, frontal_alpha713, frontal_delta, posterior_alpha, mu_alpha,
     eeg_source, group, notes
     ```
     - `n_units` is the number of runs, sessions or attempts in the slope.
     - `unit_type` is "run", "session", "attempt" or "trial_block".
     - `slope_z` is the slope z-scored within this dataset.
     - `eeg_source` is "rest" or "task".
     - `group` holds any intervention or condition.
7. **Addendum (2026-10-07, from the PI, issued while the teams were running).** In the original finding, the predictive alpha was NOT baseline-corrected. The primary predictor must therefore be ABSOLUTE log10 band power. It must not be:
   - normalised to a pre-stimulus/baseline period (no dB change, ERD/ERS or percent change);
   - expressed as relative power (band / total).

   Any baseline-corrected or relative-power variant is exploratory only. If a dataset's files are already baseline-corrected, use the raw or un-corrected files where they exist, and say so in the report. If a data problem forces a deviation, record it in PREREG.md and report the absolute version alongside it.
8. **Be tenacious.** Make it work end to end. If something truly blocks you, report exactly what and why.
