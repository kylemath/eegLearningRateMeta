> Saved by the main session verbatim from the reaching team's hand-back (subagents cannot write report files).

**Verdict: NOT REPLICATED.** In the EEG-VML 3D reaching dataset, pre-experiment rest frontal alpha did not predict the learning slope: r = −.17, 95% bootstrap CI [−.44, +.13], p = .34, n = 34. The CI's upper end excludes the original r ≈ .5.

### Primary test
PREREG.md was written at 2026-10-07 12:57 MDT, before any EEG–behaviour association was computed. Before that I had looked only at behaviour distributions and EEG quality checks.

- **Predictor:** absolute log10 Welch power at 8–12 Hz.
  - Averaged over AF3, AF4, F3, F1, Fz, F2, F4 (all present).
  - Recording: the 5-min eyes-open `preExperimentRest`.
  - Processing: 0.5 Hz high-pass, common-average reference, 2-s Hann windows, artifact-window rejection.
- **Outcome:** each subject's OLS slope of trial performance on ln(trial).
  - Performance is −ln NARJ, so higher means smoother.
  - Trials 1–100 (the two unweighted blocks), with the paper's 3-SD trial trimming.
- **Result:** r = −0.169, CI [−0.443, 0.129], p = .340, n = 34. Spearman ρ = −0.19, p = .27.
- **Regression (standardised), slope ~ alpha + baseline performance (mean of trials 1–10):**
  - Alpha: β = −0.12 [−0.41, 0.16], p = .37.
  - Baseline: β = −0.62, p = .0001 (people who start worse improve more).
  - R² = .41.
  - Adding age changes little: β_alpha = −0.14, p = .35.
  - There are no groups or conditions in this dataset.
- **Outlier check:** the paper's robust-z rule excluded nobody, so r is unchanged.

### Dataset as verified
- **Download:** an 18 GB zip with 34 MATLAB v5 `S<k>.mat` files, `channels.csv` and `_README.pdf`. Each file was pulled by HTTP range request, its features extracted, then deleted. Features are kept in `feats/` (437 MB, git-ignored).
- **Subjects:** all 34 processed; male, right-handed, ages 19–44.
- **EEG:** 120 channels at 500 Hz, reference electrode TPP9h, no Oz.
  - Rest before and after the task: 5 min each, eyes open.
  - 250 trials, each with a 5-s baseline, planning, go and reward phase.
- **Movement data:** 3D trajectories of the hand during the go phase, at 960 Hz. False starts are empty cells.
- **The 0–100 score is not stored.** I recomputed NARJ from the trajectories following the paper.
  - It matches the paper's scale: median subject mean −7.70 vs about −7.75 in the paper.
  - The group learning curve matches the paper's: a steep rise over about 10 trials, then a plateau by about 40.
- **Group learning is real:**
  - Mean slope +0.195, t(33) = 5.7, p = 2e-6.
  - Block 5 minus block 1: +0.32, p = 1e-5.
  - The 1 kg weight cost a little: coefficient −0.06, p = .01.
- **Reliability:**
  - Slope, odd vs even trials: r = .68 (Spearman-Brown .81).
  - Rest alpha, odd vs even windows: .998.
  - Rest alpha before vs after the task: r = .95. Alpha rose after the task by 0.057 log10 units (p = .002), as in the paper.
  - Rest vs trial-baseline frontal alpha: r = .74.
- **Data quality:**
  - Bad channels: median 1.5 per subject. The only frontal one dropped was S33 (AF4 and F4).
  - Clean rest windows: median 270 of 299.

### Exploratory results
These are uncorrected, from about 68 tests, so about 3 nominal hits are expected by chance.

- **Other bands and regions vs the primary slope — all null:**
  - frontal 7–13 Hz: r = −.14
  - frontal delta: r = −.02
  - posterior alpha: r = −.18
  - central mu: r = −.03
  - Fz: r = −.15
- **Other EEG sources vs the primary slope — all null:**
  - block-1 trial-baseline (task) frontal alpha: r = −.08, p = .64 (β = −.07 with baseline in the model)
  - raw-reference rest: r = −.04
  - post-task rest: r = −.04
- **Other learning measures within blocks 1–2 vs frontal alpha — all null:**
  - linear slope over block 1: r = −.09
  - linear slope over trials 1–100: r = −.21
  - gain (trials 81–100 minus 1–10): r = −.13
- **Whole 250-trial session — weak negative results, opposite to the hypothesis:**
  - slope with a weight-block term: r = −.37, p = .03
  - block 5 minus block 1: r = −.35, p = .04
  - posterior alpha shows the same: r = −.42 (p = .01) and −.40 (p = .02)
  - None of these survive correction for the number of tests.
- **Weight adaptation:** alpha vs the cost of adding the weight, r = .19 (p = .29); alpha vs learning within the weighted blocks, r = −.18 (p = .30).
- **Delta findings, probably spurious:**
  - Frontal delta vs the weight-block coefficient: r = .39, p = .02.
  - Frontal delta vs exponential-fit amplitude: r = .44, p = .009. These fits are unstable (time constant median 8 trials, SD 155).
- **The paper's own outcome** (mean smoothness over trials 1–100): frontal alpha r = .03, posterior alpha r = .08. This agrees with the paper, where no single alpha component predicted skill.
- **Whole-scalp maps:** nothing survives correction.
  - Alpha: largest |r| = .33 at Iz; minimum FDR q = .90; max-permutation p = .30.
  - Delta: largest |r| = .24; minimum q ≈ 1.
- **Power at n = 34:** .86 to detect r = .5, .41 for r = .3. The smallest effect detectable with 80% power is |r| = .46.

### Deviations from COMMON_SPEC
1. **The slope is on ln(trial), not the linear trial number.** Learning saturates by about 40 trials, so a linear fit would mostly measure the plateau. The linear versions are reported as exploratory and are null.
2. **Performance is my recomputed −ln NARJ, not the on-screen score.** The score was an unpublished, order-preserving inverse of NARJ and is not stored.
3. **The posterior region is O1, O2, PO3, POz and PO4,** because there is no Oz.
4. **Rest spectra use 2-s windows (0.5 Hz steps).** Bands include their edges: 8–12, 7–13 and 1–4 Hz.
5. **The PI's absolute-power addendum (rule 7) arrived before PREREG.md was written, so nothing needed amending.**
   - The primary predictor was always absolute log10 power, with no baseline correction and no relative power.
   - The trial-baseline variant is also absolute power. "Baseline" there is the task's 5-s rest phase, not a correction.

### Caveats
- **The task is very different from the original.** This is about an hour of reaching, where smoothness feedback saturates within about 40 trials; the original was hours of Space Fortress practice. Here the "slope" mostly measures how much someone had to improve: it correlates r = −.63 with starting performance.
- **n = 34 is powered for r = .5 but not r = .3.** A small positive effect up to the CI's top (+.13) cannot be excluded.
- **NARJ is computed from unfiltered motion capture, as in the paper.** Trial-to-trial noise (SD about 0.5) is as large as the learning effect, though the slope's reliability (.81) is adequate.
- **The whole-session negative correlations are post hoc and uncorrected.** They should not be read as a reversed effect.
- **The paper's subject-exclusion screen can't be reproduced exactly** from what it publishes.

### Files
All paths are under `/Users/kylemathewson/eegLearn/eeg_replication_reaching/`.
- **Pre-registration:** `PREREG.md`
- **Code:**
  - `code/01_extract.py`: download and features
  - `code/beh.py`: NARJ and learning outcomes
  - `code/02_analyze.py`: all statistics and figures; `02_analyze.py beh` was the behaviour-only run before PREREG
- **Results:**
  - `results/subject_table.csv`: all required COMMON_SPEC columns, 34 rows
  - `results/subject_table_full.csv`, `results/behaviour_subject.csv`, `results/trials.csv`
  - `results/correlations.csv`, `results/regressions.json`
  - `results/chanmap_alpha.csv`, `results/chanmap_delta.csv`
  - `results/checks_stdout.txt`, `results/behaviour_stdout.txt`, `results/analysis_stdout.txt`
- **Figures:** `figures/primary_scatter.png`, `figures/learning_curves.png`, `figures/channel_map.png`, `figures/rest_spectra.png`
- **Other:** `.gitignore`, `extract.log`

**To rerun:** `python code/01_extract.py 6`, then `python code/02_analyze.py`, using `/private/tmp/claude-501/venv`.
