> Saved by the main session verbatim from the Kim-2022 team's hand-back (subagents cannot write report files).

**Verdict: NOT REPLICATED.** The pre-registered verdict rule gives this result, but only narrowly. The estimate is positive and the CI upper bound (.43) is close to the original r ≈ .5.

# Does session-1 EEG alpha predict BCI learning slope? Test of Mathewson et al. (2012) in Kim et al. (2022)

## Primary statistics (pre-registered, PREREG.md, written 2026-10-07 12:05 MDT)
- **Predictor:** frontal alpha from the eyes-open session-1 resting EEG, before any BCI. Absolute log10 Welch power at 8-12 Hz, common-average reference (CAR), ROI = AF3/AF4/F3/F1/FZ/F2/F4.
- **Outcome:** PVC learning slope over the 24 runs of both sessions (LR+UD, task-adjusted).
- **Result:** **r = +0.165, 95% bootstrap CI [-0.103, +0.427] (10,000 resamples), p = .358, n = 33.** Spearman ρ = .22, p = .22.
- **Verdict rule:** REPLICATED needs r > 0 and p < .05. NOT REPLICATED needs p ≥ .05 and a CI upper bound < .5. Here p ≥ .05 and the upper bound is .43, so the rule gives NOT REPLICATED.
- The CI is wide (n = 33). It excludes r = .5, but not effects of about .3-.4.
- **Regression** (standardized; results/regressions.json): slope ~ alpha + baseline PVC + group (MM/MC dummies, CM reference).
  - β_alpha = .27 [-.07, .62], p = .12.
  - β_baseline = -.46, p = .009 (regression to the mean/ceiling).
  - Group n.s. R² = .27.
  - With a binary session-1 meditation covariate instead: β_alpha = .24, p = .16.
- **Secondary pooling measure** (session-1 ITI alpha, defined exactly as in the Stieger pipeline): frontal_alpha_iti vs the same slope gives **r = +0.343 [0.003, 0.655], p = .051**, ρ = .37, p = .036. Adjusted for baseline and group: β = .38 [.06, .71], p = .024. frontal_delta_iti (1-3 Hz): r = +.355 [.06, .60], p = .042. Both are secondary and uncorrected. Rest and ITI frontal alpha correlate at r = .81 across subjects.

## Dataset as verified
- **Source:** figshare 21644429, CC BY 4.0, 182 files, 55.9 GB.
  - Downloaded only the needed files: 37 RestingState + 36 Session1 + 35 Session2 = 108 .mat files, about 37 GB.
  - Streamed: each file was downloaded, features were extracted, and the raw file was deleted. feats/ holds 869 MB and is git-ignored.
  - Intervention EEG (about 18 GB) was not needed and not downloaded.
- **README and paper confirmed:**
  - 37 BCI-naive subjects.
  - 62 EEG channels: 68channelBCI.loc minus M1, M2, VEO, HEO, EKG, EMG. CB1/CB2 are included. 1000 Hz, Neuroscan.
  - Files are raw: DC offsets present, not baseline-corrected.
- **RestingState:** 300-343 s, recorded at the start of session 1 before any BCI. The paper states eyes OPEN.
- **Sessions:** every session file has 300 trials = 12 runs × 25 trials. Order: LR 1-3, UD 4-6 → 20-min intervention → LR 1-3, UD 4-6. This was checked in all 71 files.
  - Session 1 was also preceded by one LR and one UD practice run that were not saved.
  - Trial structure: 2 s ITI (pre-cue), 2 s target, up to 6.04 s feedback, 1 s.
  - Results: hit/miss/invalid. Invalid = timeout, 17.5% of trials. No run had fewer than 5 valid trials.
- **Groups:** this is a crossover-type design, not simply meditation vs control.
  - MM (n=10): meditation in both sessions. MC (12): meditation then control. CM (15): control then meditation.
  - Groups were assigned after session-1 part 1 to balance performance.
  - Inter-session interval: 2-28 days (median 7).
- **Exceptions (README, confirmed):**
  - S06 session 2 is unreliable, so excluded. Its PVC is 59% vs 77% in session 1.
  - S15 and S25 have session 1 only. S31 has session 2 only, plus rest.
  - The primary sample is therefore **n = 33** (MM 10, MC 10, CM 13).
- **Group learning is present:**
  - Mean slope +0.37 pp/run (SD .68, p = .003).
  - Session-2 minus session-1 gain: +4.8 pp (p = .004).
  - UD learned more (+0.53 pp/run, p = .002) than LR (+0.22, p = .17). LR starts near 75% PVC.
  - Within session 1 alone there is no significant slope (+0.19, p = .44).
  - Slope does not differ by group (ANOVA p = .72).

## Methods (code/01_extract.py, 02_analyze.py, 03_checks.py)
**Rest predictor:**
- 0.5 Hz high-pass (4th-order zero-phase Butterworth); CAR excluding CB1/CB2.
- Cut into 2 s non-overlapping epochs. Welch per epoch: 1 s Hann window, 50% overlap, 1 Hz bins.
- Stieger rejection rules: bad channels have robust z > 3 of log broadband power; bad epochs have |robust z| > 3. On average 1.6 bad channels and 147 epochs kept.
- Average power across epochs → log10 of mean 8-12 Hz power → mean over the ROI.
- Delta = 1-4 Hz (COMMON_SPEC). Posterior = O1/OZ/O2/PO3/POZ/PO4. Mu = C3/CZ/C4.

**ITI predictor (frontal_alpha_iti, frontal_delta_iti):**
- Identical to Stieger: per-trial high-pass on the whole trial, CAR excluding CB1/CB2, first 2000 samples of every session-1 trial (all 300).
- Same Welch settings, rejection, and log/ROI order.
- Delta uses Stieger's 1-3 Hz. A 1-4 Hz version is in frontal_delta_iti_1to4.
- Kim has no artifact flag and no flagged noise channels, so those two Stieger steps are vacuous.

**Outcome:**
- Per-run PVC = hits/(hits+misses).
- Per subject, OLS of PVC on global run index 1..24 with a task (LR/UD) indicator. Equivalently, this is the mean of the LR and UD slopes.
- Run index was chosen over a session-aware model in PREREG. The session-aware decomposition is reported as exploratory.
- Baseline = mean PVC of session-1 part-1 runs (runs 1-6).

**Statistics:**
- Pearson r, percentile bootstrap (10,000 resamples), Spearman.
- Standardized OLS.
- Channel maps with BH-FDR and a max-|r| permutation test (5000 permutations).

## Exploratory results (uncorrected; results/correlations.csv)
| analysis (vs primary slope unless noted) | r [95% CI] | p |
|---|---|---|
| rest frontal delta 1-4 Hz | .36 [.08, .60] | .040 |
| rest posterior alpha | .18 | .33 |
| rest central mu | .10 | .59 |
| rest frontal alpha 7-13 Hz | .21 | .24 |
| rest frontal alpha, raw reference | .06 | .75 |
| ITI frontal alpha 7-13 Hz | .39 | .025 |
| ITI frontal alpha, pre-intervention trials only | .39 | .025 |
| ITI frontal alpha, raw reference | .17 (ρ = .37, p = .04) | .34 |
| target-window (2-4 s) frontal alpha | .29 | .10 |
| per task: rest alpha vs LR slope / UD slope | -.09 / .34 | .62 / .054 |
| per task: ITI alpha vs LR slope / UD slope | .05 / .46 | .77 / .007 |
| UD regression: rest alpha + UD baseline + group | β = .35 [.02, .68] | .037 |
| rest alpha vs within-session-1 slope | .10 | .59 |
| ITI alpha vs within-session-1 slope | .14 | .45 |
| rest alpha vs within-S1 slope, all 36 subjects with S1 | .06 | .74 |
| rest alpha vs session-2 minus session-1 gain | .13 | .46 |
| ITI alpha vs S2-S1 gain | .32 | .071 |
| rest delta / ITI delta vs S2-S1 gain | .35 / .39 | .048 / .025 |
| ITI alpha vs UD gain | .46 | .007 |
| rest alpha vs log-run slope / last-6-minus-first-6 | .10 / .19 | .58 / .30 |
| rest alpha vs session-aware within-session slope | .17 | .33 |
| SENSITIVITY: add S06/S15/S25/S31 using their 12-run single-session slope (n = 37) | .04 | .82 |
| rest alpha vs slope, session-1 meditation (n = 20) / control (n = 13) | .25 / .04 | .29 / .89 |
| baseline PVC vs slope | -.43 | .013 |

**Channel maps** (figures/channel_map.png, results/chanmap_*.csv):
- **Rest alpha:** max r = .37 at AF3. Min FDR q = .69, max-permutation p = .20. Nothing survives correction.
- **Rest delta:** max r = .44 at C1. Min q = .08, max-permutation p = .10. A broad positive map.
- **ITI alpha:** AF3 r = .54, which survives the max-|r| permutation correction (p = .011) but not FDR (q = .16).
- **ITI delta:** FC1 r = .49 (max-permutation p = .048, q = .051).
- The ITI maps were not in the PREREG channel-map list (which named rest alpha/delta), so treat them as post hoc.
- The strongest positive values also sit on lateral temporal and edge channels (T7/T8, TP7/TP8, FT7/FT8, F7/F8), and frontopolar FP1/FP2 are negative. That pattern suggests muscle or eye contributions to "frontal" power. It is not a clean alpha topography.

**Reliability and power** (results/checks_stdout.txt):
- Slope split-half (odd/even runs, Spearman-Brown) = .81.
- Frontal alpha split-half = .997 for both rest and ITI.
- Sanity check: posterior > frontal alpha (p < 1e-4); frontal-posterior r = .92.
- At n = 33, power is .85 for r = .5 and .40 for r = .3. The minimum detectable effect at 80% power is r = .47.

## Deviations from COMMON_SPEC / PREREG
1. **Group covariate:** the design is a 3-arm crossover (MM/MC/CM), not a single meditation-vs-control factor. The covariate is 3-level group, with session-1 intervention (binary) as an alternative.
2. **Primary sample:** restricted to the 33 subjects with two reliable sessions, so that every slope covers the same 24-run horizon.
3. **ITI measure:** uses Stieger's 1-3 Hz delta for poolability, not the COMMON_SPEC 1-4 Hz. Both are stored.
4. **Stieger steps that do not apply:** Kim provides no artifact flags or noise-channel lists, so those steps are vacuous for both rest and ITI.
5. **Session-1 ITI includes post-intervention trials.** Stieger's session 1 had no intervention. A pre-intervention-only version gave r = .39, a similar answer.
6. **Baseline overlaps the outcome:** baseline PVC (session-1 part 1) is part of the slope's own data. Stieger's baseline was a separate session.
7. **PI addendum (rule 7, absolute power):** the primary predictor already met it (absolute log10 power, no baseline correction or relative power), and the files are raw.
   - The addendum arrived after PREREG was written.
   - It also arrived after one code-debugging run of 02_analyze.py on a partial feature set (n = 10, mid-extraction), which did compute associations.
   - No design choice was changed afterwards. A timestamped amendment is in PREREG.md.
8. **Extra analyses:** ITI channel maps and the ITI-vs-baseline/gain rows were added beyond PREREG; they are labelled exploratory.

## Caveats
- **Small n (33).** The CI [-.10, .43] cannot rule out the moderate positive effect (r ≈ .3-.4) suggested by the ITI and UD analyses. The verdict is "not the original r ≈ .5". It is not "no relation".
- **The pattern across measures is mixed.** The pre-registered eyes-open rest alpha is weak (r = .17). The task-embedded ITI version, the measure that was null in Stieger (r = .04, n = 62), is stronger here (r = .34, p = .051). Delta behaves similarly (r ≈ .36).
  - The effect is carried by UD learning and the between-session gain, not by LR or within-session-1 learning.
  - Adding the four single-session subjects drops r to .04.
  - Many uncorrected tests were run.
  - Read this as weak, unconfirmed evidence for a modest positive association in this dataset, not as a replication.
- **Eyes-open rest, not eyes-closed.** Frontal alpha with eyes open is low and close to 1/f. Lateral and edge-channel effects in the maps suggest EMG or ocular contamination; no ICA was done.
- **Task and timescale differ from the original.** This is a 2-session motor-imagery BCI (24 runs over 2-28 days) rather than the 2012 video game. Alpha/mu is itself the BCI control signal, and UD control relies on alpha-band rest-vs-imagery modulation.
- **Design confounds.** A 20-minute intervention sits between runs 6 and 7 of each session. Practice runs were discarded. Baseline performance is high for LR (~75%), so there is ceiling and regression to the mean (baseline β ≈ -.46).
- **Recording reference is undocumented.** CAR was used as primary. The raw-reference results were weaker (rest r = .06).

## Files
- PREREG.md (including Amendment 1), REPORT.md, code/01_extract.py (streamed download + features), 02_analyze.py, 03_checks.py.
- results/:
  - subject_table.csv: COMMON_SPEC columns plus frontal_alpha_iti, frontal_delta_iti and many extras. slope is NaN for the 4 non-primary subjects; their available-run slopes are in slope_all_avail/slope_single.
  - correlations.csv, regressions.json, chanmap_*.csv, run_pvc.csv, subject_outcomes.csv, analysis_stdout.txt, checks_stdout.txt.
- figures/: primary_scatter.png, channel_map.png, learning_curves.png.
- feats/ (git-ignored), art.json (figshare listing), IntervalData.xlsx, 68channelBCI.loc, README.pdf, paper.html.
- Environment: /private/tmp/claude-501/venv, plus openpyxl. Run order: python code/01_extract.py 5, then 02_analyze.py, then 03_checks.py.
