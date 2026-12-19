> Saved by the main session verbatim from the COG-BCI team's hand-back (subagents cannot write report files).

**Verdict: NOT REPLICATED.** Session-1 frontal alpha does not predict MATB learning in this dataset. The null is not precise enough to rule out modest effects up to about |r| = .37.

### Primary result
`PREREG.md` was written 2026-10-07 12:20 MDT, before any EEG–behaviour association was computed.

| | |
|---|---|
| Predictor | Session-1 pre-task **eyes-closed** rest, frontal ROI (AF3, AF4, F3, F1, Fz, F2, F4), **absolute** log10 Welch 8–12 Hz power, average reference |
| Outcome | Per-subject OLS slope across sessions 1–3 of the MATB composite (Medium + Difficult levels averaged) |
| Pearson r | **+0.015, 95% bootstrap CI [−0.335, +0.374] (10,000 resamples), p = .94, n = 29** |
| Spearman | ρ = +0.20, p = .29 |

- The CI upper bound is below .5 and p > .05, so the pre-registered rule gives NOT REPLICATED.
- Regression adjusting for baseline (session-1 composite): β for alpha = −0.07 [−0.30, 0.17], p = .56. Baseline β = −0.82, R² = .67.
- Adding the order covariates and a Cz-missing (montage batch) indicator: β for alpha = −0.10, p = .43.

### Dataset as I verified it
- **Source:** Zenodo 7413650, confirmed via the API as the latest version (v4). 29 subject zips, 31.7 GB, no login needed.
- **Subjects and sessions:** 29 subjects × 3 sessions, all complete.
- **Sessions are not exactly one week apart.**
  - Session 2 came 5.9–14 days after session 1 (median 7).
  - Session 3 came about 13–20 days after session 1.
  - **Subject 29's session 3 was 193 days after session 1.**
- **Recordings:**
  - Rest: 60 s eyes-closed and 60 s eyes-open at the start and at the end of each session.
  - MATB: Easy / Medium / Difficult, about 299 s each.
- **EEG:** 500 Hz, continuous, not baseline-corrected.
  - "64 channels" means 63 EEG plus one ECG channel.
  - Cz is missing for subjects 1–9, which have 62 EEG channels.
- **MATB levels:**
  - Easy = tracking + system monitoring;
  - Medium adds resource management;
  - Difficult adds communications and harder tracking.
- **Task order:** pseudorandomised. The three MATB levels are not run back to back, and their order is counterbalanced: all 6 orders occur 11–18 times across the 87 sessions.
  - Within-session position had no effect on performance (b = −0.003, p = .85).
  - I handled order in two ways:
    - as covariates in the regression;
    - by an order-adjusted composite: each component residualised on serial position and on the number of MATB runs already done that session.
- **Group learning is strong:**
  - Composite by session: −0.44, +0.10, +0.33 z.
  - Mean slope 0.385 z/session, t(28) = 8.4, p = 4e-9.
  - Every component improved.

### Key exploratory results
All uncorrected, about 65 tests in total.
- **Alternative EEG sources, all null:**
  - eyes-open frontal alpha: r = −.16 (n = 27), or −.17 with no channel exclusion (n = 29);
  - session-1 MATB task EEG, frontal alpha averaged over Medium + Difficult runs: r = −.08;
  - task EEG per level: −.22 to −.08;
  - relative alpha: −.11.
- **Other bands and sites:**
  - Alpha 7–13 Hz: +.02. Posterior alpha: +.04. Central mu: −.08.
  - Frontal delta: +.25 (p = .19).
  - Delta at the mu sites: r = +.31; ρ = .41, p = .026.
  - Task-EEG posterior alpha: ρ = .39, p = .037 (Pearson .19, p = .32).
- **Alternative outcomes, all null:**
  - log-index slope, last-minus-first, gain;
  - all-levels composite, each level separately, the order-adjusted composite;
  - slope on days since session 1, and excluding subject 29;
  - each component separately: |r| ≤ .28, all p ≥ .14.
- **Channel maps:**
  - Alpha: nothing anywhere (max |r| = .21, minimum FDR q = 1.0).
  - Delta: Fp1 r = .59 (n = 22, max-permutation p = .02, FDR q = .22). This is probably slow eye movements, not brain activity.
- **Reliability:**
  - Predictor: split-half = .99; test-retest across sessions = .91–.95.
  - Slope: parallel-forms .50, Spearman-Brown .67.
  - The slope correlates −.82 with baseline performance.
- **Power at n = 29:** 0.80 for r = .5, 0.35 for r = .3; minimum detectable effect r = .50.

### Deviations and caveats
- **Communications reaction time is not logged** anywhere in the data, so the composite uses communications accuracy only. It has just 4 messages per run.
- **System monitoring has no miss code.** I defined a miss as no response within 10 s, the MATB-II default timeout. The alarm-ID column for subject 14 session 3 is all 0 (a logging glitch), so those events were scored by reaction time only.
- **Subjects 17–24 log communications as an undocumented numeric array**, which I decoded myself. The resource-management target of 2500 is the MATB-II default and is not documented in the dataset.
- **Two Python environments.** The communications log and Notebook dates need Python ≥ 3.10 with `mat-io`, so `01b_behav.py` ran in a Python 3.11 venv in my scratchpad. Everything else ran in the shared venv.
- **Eyes-open rest lost 2 subjects (n = 27).** The pre-registered bad-channel rule flagged all frontal channels as bad for subjects 17 and 27, because blinks inflate the variance. I added a run without channel exclusion, which was not pre-registered; it gives the same result.
- **PI amendment.** I added a timestamped amendment to `PREREG.md` before any association was computed. It confirms the primary predictor was already absolute log10 power, and adds relative alpha as exploratory only.
- **Bootstrap resamples:** 10,000 for the primary test, 5,000 for exploratory rows.
- **Download and processing incidents:**
  - Range requests to Zenodo got HTTP 429, so I downloaded whole zips (verified by byte size and zip checksums), extracted what was needed, then deleted them. Features are 430 MB and git-ignored.
  - Orphaned curl processes from an earlier killed run corrupted some partial zips. The size check caught them and they were re-downloaded.
  - Another team's `pkill` hit this folder, and a duplicate instance of my extractor ran for a while.
  - `code/01c_verify.py` confirms all 29 subjects are complete and every file loads.
- **Main caveat:**
  - **Short, sparse outcome:** the slope is just (session 3 − session 1)/2. It has modest reliability (.67) and is dominated by session-1 performance and regression to the mean. It also mixes practice with a week of retention, and covers only about 15 min of MATB per session, unlike 2012's within-day acquisition over many games.
  - **Underpowered for small effects:** n = 29 cannot rule out effects of r ≈ .3 in either direction.

### Files
In `/Users/kylemathewson/eegLearn/eeg_replication_cogbci/`:
- `PREREG.md`, `REPORT.md`
- `code/01_extract.py`, `01b_behav.py`, `01c_verify.py`, `02_analyze.py`, `03_checks.py`
- `results/subject_table.csv`, `correlations.csv`, `regressions.json`, `checks_stdout.txt`, `analysis_stdout.txt`, `session_scores.csv`, `matb_runs_scored.csv`, `notebook.csv`, `chanmap_alpha.csv`, `chanmap_delta.csv`
- `figures/primary_scatter.png`, `learning_curves.png`, `channel_map.png`, `spectra.png`
