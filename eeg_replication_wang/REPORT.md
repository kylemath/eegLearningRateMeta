> Saved by the main session verbatim from the Wang-2026 team's hand-back (subagents cannot write report files).

**Verdict: REPLICATED** (pre-registered rule r > 0 and p < .05). The result is limited in scope; see the caveats.

### Primary result
- `PREREG.md` was written 2026-10-07 at 12:59 MDT, before any EEG–learning association was computed.
- **Predictor:** absolute log10 frontal alpha, 8–12 Hz, with no baseline correction (as the PI addendum requires).
- **Outcome:** the slope of 1D PVC (hits/(hits+misses)) over the 10 feedback runs of sessions 1–2.

| Test | Result |
|---|---|
| Pearson r | **+0.47** |
| 95% bootstrap CI (10,000 resamples) | **[0.21, 0.70]** |
| p | **.0025** |
| n | **39** |
| Spearman ρ | .49 (p = .002) |
| slope ~ alpha + baseline + group | β(alpha) = .37, p = .020 (R² = .31) |
| slope ~ alpha + baseline | β(alpha) = .47 (baseline β = −.03) |
| Partial r controlling for group | .44, p = .006 |

**BCI2000-decoder group alone** (the group most comparable to Stieger):
- r = .17, CI [−.64, .93], p = .69, n = 8.
- With baseline added, β(alpha) = .09, p = .85.
- This is uninformative: power for r = .5 at n = 8 is .23.

**The other groups:** the sign is positive in all four groups.
- EEGNetControl: r = .48 (n = 8)
- TactileControl: r = .69 (p = .058, n = 8)
- JointLearning: r = .45 (n = 15)
- The three EEGNet-decoder groups pooled: r = .53, p = .002, n = 31

### Dataset as verified
**Source and download**
- KiltHub (figshare) article 32293995, doi 10.1184/R1/32293995.v1, CC BY-NC 4.0.
- It holds 4 zips plus README.txt: 1,563 run-level MATLAB v7.3 files, 64.8 GB.
- Each file holds a `runData` struct. `trialInfo` is a MATLAB table object, decoded with `mat-io` (installed `--no-deps` into the venv).
- Files were streamed one zip member at a time over HTTP range requests (`remotezip`): extract, then delete.
  - `data/` is now empty and `feats/` holds 2.9 GB.
  - Free disk stayed at about 980 GB or more.

**Subjects and groups**
- 39 folders: BCI2000Control 8, EEGNetControl 8, JointLearning 15, TactileControl 8. IDs restart at S001 in each group.

**Recording**
- 62 channels (Neuroscan 10-10, including CB1 and CB2), 1000 Hz.
- The signal is raw: DC offsets, no filtering.
- Units are undocumented. Absolute log alpha sits about 3 log units above Stieger's, so z-score within dataset before pooling.

**Trial segmentation**
- **There is no ITI, no pre-cue period and no rest anywhere in the release.**
- BCI2000-style runs: one cell per trial, 440–6040 samples, starting at feedback onset. The 2 s ITI + 2 s cue before each trial is not released.
- EEGNet-style runs: a fixed 5000 samples from MI/feedback onset.

**Session structure**
- **EEGNet, Tactile and JointLearning groups:** every session has run01, a no-feedback calibration run (60 × 5 s), then runs 02–06 with feedback (30 trials each).
  - Sessions 1–2 are 1D left/right.
  - Sessions 3..N are 2D (targets 0–3). Their `meta.task_type` wrongly says "1D".
  - N is 4, 6 or 8.
- **BCI2000Control:**
  - Sessions 1–2: BCI2000 LR.
  - Session 3: LR + UD.
  - Sessions 4–6: BCI2000 2D.
  - Sessions 7–8, for 3 subjects only: EEGNet runs.
- **run0** is a 25-trial BCI2000 LR feedback screening run, present for all 39 folders.

**Behaviour**
- `trialInfo` holds hit, miss, abort and `online_acc`.
- The group learns: the primary-series slope is +0.72 pp/run (p = .018).
- JointLearning is fastest and best, but the group ANOVA on slope is p = .25.

**The 31-vs-39 discrepancy**
- 31 = 15 + 8 + 8, which is exactly the three EEGNet-decoder groups. BCI2000Control is most likely an extra cohort.
- I could not read the paper: the Nature page needs a login.
- A spectral-fingerprint identity test found no clear same-person folders:
  - Session 1 vs session 2 of the same folder self-match at 95%.
  - The maximum cross-folder similarity is .72, against a median within-folder split-half similarity of .89.
- A few mutual-best pairs (.58–.72) cannot be excluded. Dropping one member of each post hoc leaves the result unchanged: r = .56, n = 33.

**Data-integrity problems**
1. EEGNetControl S003 and S007 have byte-identical run0 EEG.
2. EEGNetControl run0 files do not match their own folders' session EEG: only 1 of 8 does, against 28 of 31 folders in the other groups. They are mislabelled or come from other people, so run0 could not be the primary source.
3. `task_type` is mislabelled for 2D EEGNet sessions, so task class was derived from the target codes.

### Methods
Code is in `code/`. Run order: `01_extract_wang.py`, `00_behaviour.py`, `05_identity_wang.py`, `02_analyze_wang.py`, `03_checks_wang.py`. The extract script was renamed because another team's `pkill 01_extract` killed my first run.

**Predictor** (Stieger `predictors()` logic reused exactly):
- Linear detrend, then 0.5 Hz zero-phase high-pass.
- Common average reference excluding CB1/CB2.
- Welch PSD: 1 s Hann windows, 50% overlap.
- Robust-z rejection of bad channels and bad trials.
- Trial-mean power, then log10, then ROI mean.
- Frontal ROI: AF3, AF4, F3, F1, Fz, F2, F4.
- **Source:** sess01_run01, the whole released trial. This is a BCI2000 LR feedback run for BCI2000Control and the no-feedback calibration run for the other groups.
- Split-half reliability is .99.
- **ITI proxy for pooling:** `frontal_alpha_iti` and `frontal_delta_iti` (delta 1–3 Hz, the Stieger definition) use the first 2000 ms of each trial. This is the Stieger 2-s window and estimator. **It is not a true ITI.** It correlates .98 with the primary predictor.

**Outcome**
- Run-level PVC; a run is valid with at least 5 decided trials.
- Series: runs 02–06 of sessions 1–2, x = 1..10. run01 is excluded, so predictor and outcome share no data.
- All 39 subjects have 10 valid runs. Slope split-half reliability is .60.
- `unit_type` = "run".

### Exploratory results (uncorrected)
**Predictor variants**

| Predictor | r | p |
|---|---|---|
| Alpha 7–13 Hz | .47 | |
| Fz alpha | .45 | |
| Frontal delta 1–4 Hz | .28 | .085 |
| Frontal theta | .32 | |
| Frontal beta | .45 | |
| Broadband 1–40 Hz | .34 | |
| Posterior alpha | .36 | .025 |
| Mu alpha (C3/Cz/C4) | .40 | .011 |
| Relative alpha (exploratory per PI addendum) | .26 | .11 |
| ITI proxy | .41 | .009 |
| Recorded reference | .43 | |
| All session-1 runs | .46 | |
| run0, self-matched folders only (n = 29) | .40 | .03 |

**Outcome variants**

| Outcome | r | p |
|---|---|---|
| Online-accuracy slope | .45 | .004 |
| Log-run slope | .46 | |
| Last − first | .34 | |
| Gain | .39 | |
| Session 2 − session 1 PVC | .51 | .001 |
| Mean PVC level | .10 | ns |
| **Later 2D-phase session slope (n = 30)** | **−.33** | .077 (ρ = −.38, p = .04) |
| Baseline vs slope | −.07 | |

**Channel map**
- Alpha r is positive almost everywhere: 55 of 62 channels at FDR q < .05.
- Max r = .58 at T7; max-permutation p = .002.
- Nothing survives correction for delta.

**Robustness regressions**
- Alpha + broadband + baseline + group: alpha β = .41, p = .09; broadband β = −.05.
- Adding trial count and bad-channel count: alpha β = .38, p = .016.

**Power and reliability**
- Power is .91 for r = .5 and .46 for r = .3 at n = 39. The minimum detectable r at 80% power is .44.
- Frontal and posterior alpha correlate .94 across subjects.

### Deviations from the spec and the brief
1. **Predictor window.** No ITI or pre-cue exists, so the predictor uses the whole released trial. The `_iti` columns are a proxy only.
2. **Predictor source.** It is sess01_run01, not run0, because of the run0 mislabelling. The paradigm differs by group: feedback BCI2000 for one group, no-feedback calibration (possibly with tactile stimulation) for the others.
3. **Outcome unit.** The outcome is a run-level 1D slope over sessions 1–2, not a session-level slope. Only 2 sessions are 1D for 31 of 39 subjects. The session difference is reported as exploratory.
4. **Detrending.** Data were detrended before the high-pass, because of the DC offsets.
5. **Debug run.** One analysis run was made, after PREREG, while late-session files were still extracting. The primary numbers did not change.

### Caveats
- **Early learning only, and the sign flips later.** The effect is in early, short-term 1D learning over 2 sessions. In the later 2D phase it reverses sign (marginally).
- **Decoder adaptation is mixed in.** The EEGNet decoders are recalibrated each session, so the slope mixes human and machine learning. People with strong rhythms may give more decodable data.
- **The Stieger-like comparison is uninformative.** The fixed-decoder, Stieger-like subgroup gives r = .17 at n = 8.
- **Not specific to frontal alpha.** Beta, theta and broadband power also correlate, and the scalp map is global. The evidence points to absolute rhythm amplitude in general, not a frontal-specific effect.
- **Task EEG, not rest.** The predictor comes from task recordings.
- **Precision is limited.** n = 39, slope reliability is .60, and the CI is wide.
- **Contrast with Stieger.** Stieger found r = .04 at n = 62. The differences in timescale, decoder and predictor window should be modelled in the pooled analysis.

### Files
- **Top level:** `PREREG.md`, `REPORT.md`, `.gitignore`, `README.txt` (the dataset README), `art.json`, `zip_members.json`, `extract.log`.
- **code/:** `fetch.py`, `01_extract_wang.py`, `00_behaviour.py`, `05_identity_wang.py`, `02_analyze_wang.py`, `03_checks_wang.py`.
- **results/:**
  - `subject_table.csv` (39 rows): the COMMON_SPEC columns plus `frontal_alpha_iti`, `frontal_delta_iti`, `iti_note`, `slope_groupcentered`, `slope_onlineacc`, `slope_2D_session`, `frontal_alpha_run0`, `run0_pvc`, `n_trials_pred`.
  - Statistics: `correlations.csv`, `regressions.json`, `chanmap_alpha.csv`, `chanmap_delta.csv`, `checks_stdout.txt`, `analysis_stdout.txt`.
  - Behaviour: `run_table.csv`, `primary_runs.csv`, `session_pvc_LR.csv`, `session_pvc_2D.csv`.
  - Identity checks: `run0_identity_match.csv`, `identity_best_partner.csv`, `identity_similarity.csv`, `identity_stdout.txt`.
- **figures/:** `primary_scatter.png`, `channel_map.png`, `learning_curves.png`.
- **feats/:** per-run npz feature files, git-ignored.
