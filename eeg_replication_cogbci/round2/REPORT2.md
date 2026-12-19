> Saved by the main session verbatim from the COG-BCI round-2 team's hand-back (subagents cannot write report files).

**Verdict: NOT REPLICATED.** In COG-BCI, session-1 alpha (7–12 Hz, linked near-mastoid reference) does not predict the MATB learning rate. The primary partial r is −0.135 [95% bootstrap CI −0.49, +0.29], p = .49, n = 29. Under the pre-registered rule (partial r > 0 and p < .05) this is not a replication.

## COG-BCI round 2: re-test with the 2012 protocol (PROTOCOL2012_SPEC)

### Pre-registration
`round2/PREREG2.md` was written 2026-10-07 15:17 MDT, before any round-2 EEG feature was extracted and before any association was computed.

It is **not blind**. The round-1 null results were known when it was written, and it says so. All design choices come from PROTOCOL2012_SPEC.

### Reference used (verified)
- **The dataset has no TP9, M1 or M2.**
  - The dataset PDF says electrode 10 was used as the ECG lead (on the left fifth intercostal space).
  - In the actiCap 64 standard layout, electrode 10 is TP9. The channel order confirms it: …T7, [missing], CP5…
  - TP10 exists, so only one mastoid-site channel is available.
- **Primary reference: (TP7 + TP8)/2**, the near-mastoid fallback pair that the spec names.
  - Re-referencing was applied to the continuous, 0.5 Hz high-passed data, before computing spectra.
  - TP7 and TP8 were not flagged bad in any subject's rest or task recording, so no subject was lost to the reference.
- **The online recording reference is not documented** in the dataset.
- **Exploratory references:** TP10 alone (single right mastoid), common average reference (CAR, the round-1 reference), and the recorded reference.

### Design
- **Data:** Zenodo 7413650 v4.
  - Whole subject zips were downloaded with curl, 3 in parallel, because range requests returned HTTP 429 in round 1.
  - Only the session-1 recordings were extracted: `RS_Beg_EC`, `MATBeasy`, `MATBmed` and `MATBdiff`.
  - Raw files and zips were deleted after extraction. All 29 subjects completed with no errors.
  - The rebuilt CAR spectra match the round-1 features exactly (checked on sub-01).
- **Spectra:** the round-1 pipeline.
  - 2-s epochs; Welch with 1-s Hann windows and 50% overlap; 1-Hz bins.
  - Epochs with a robust z above 3 on broadband log power were rejected.
  - Bad channels used the round-1 rule (flat, or robust z > 3) and were set to NaN.
  - On average 29.4 of 30 epochs were kept; 0.9 channels per subject were bad.
- **Predictor:** absolute log10 mean power over 7–12 Hz, with no baseline correction.
  - **Primary site: the mean of 60 scalp channels.** These are the 61 channels common to all subjects, minus TP7/TP8. Cz is excluded because it is missing for subjects 1–9.
  - Also reported: F3 and the round-1 frontal ROI (AF3, AF4, F3, F1, Fz, F2, F4).
- **EEG sources:**
  - Primary: session-1 pre-task eyes-closed rest (the round-1 primary).
  - Also reported: session-1 MATB task EEG, averaged over the Medium and Difficult runs (about 10 min). This is the in-game analogue of 2012.
- **Outcome:** r from composite = a + r·ln(session) over sessions 1–3, fitted per subject by OLS.
  - The composite is the round-1 `session_scores.csv` column `primary` (z-composite of Medium + Difficult).
  - Mean r = 0.71 (SD 0.46), t(28) = 8.3, p = 5e-9.
- **Initial performance:** the session-1 composite. It correlates −0.82 with r.

### Primary results (n = 29; 10,000-resample subject bootstrap)

| Source / reference / site | Partial r (controlling initial perf) [95% CI], p | Simple r [95% CI], p |
|---|---|---|
| **Rest EC, mastoid, all-channel (PRIMARY)** | **−0.135 [−0.49, 0.29], p = .49** | −0.021 [−0.37, 0.35], p = .91 |
| Rest EC, mastoid, F3 | −0.124 [−0.50, 0.33], p = .53 | −0.006 [−0.35, 0.37], p = .97 |
| Rest EC, mastoid, frontal ROI | −0.123 [−0.48, 0.33], p = .53 | +0.018 [−0.33, 0.40], p = .93 |
| MATB task, mastoid, all-channel | −0.025 [−0.41, 0.43], p = .90 | +0.035 [−0.30, 0.40], p = .86 |
| MATB task, mastoid, F3 | −0.163 [−0.51, 0.26], p = .41 | −0.111 [−0.43, 0.23], p = .57 |
| MATB task, mastoid, frontal ROI | −0.161 [−0.51, 0.26], p = .41 | −0.129 [−0.45, 0.22], p = .51 |

2012 reported a partial r of .39 and a simple r of .46. Every CI here excludes .46. All primary-reference partial CIs exclude .39 except the task all-channel one (upper bound .43).

### Exploratory results (uncorrected)
- **Average reference (CAR):**
  - Rest all-channel: partial −0.126 (p = .52), simple −0.005. F3 partial −0.106; frontal partial −0.116.
  - Task all-channel: partial −0.025, simple +0.034.
  - Mastoid and CAR all-channel alpha correlate r = .99 across subjects. Changing the reference barely changes the between-subject ranking here.
- **TP10 single reference:**
  - Rest all-channel: partial −0.165, simple −0.050.
  - Task all-channel: partial −0.182, simple +0.073.
- **Recorded reference:** rest all-channel partial −0.129; task all-channel partial −0.086.
- **Sensitivity checks:**
  - Excluding sub-29 (session 3 at 193 days): partial −0.247, p = .21.
  - Using the round-1 linear slope as the outcome: partial −0.132.
- **FOOOF** (2–40 Hz, fixed aperiodic, mastoid reference): median fit R² is .985 for rest and .970 for task.

  | Measure | Rest partial r / simple r | Task partial r / simple r |
  |---|---|---|
  | All-ch aperiodic offset | −.02 / +.06 | +.12 / −.10 |
  | All-ch aperiodic exponent | −.06 / −.05 | +.13 / −.18 |
  | All-ch aperiodic power at 10 Hz | +.06 / +.16 (Spearman ρ = .40, p = .03) | −.06 / +.16 |
  | All-ch periodic alpha | −.31 (p = .11) / −.24 | +.01 / −.32 (p = .09) |
  | F3 periodic alpha | −.35 (p = .07) / −.27 | −.18 / **−.50 (p = .006)** |

  - None of these components shows a positive, 2012-like relation once initial performance is controlled.
  - The only nominally significant Pearson result is task F3 periodic alpha, and it is in the **opposite** direction (more alpha above 1/f goes with slower learning). It is not significant as a partial correlation (p = .36) and is one of about 70 uncorrected tests.
  - The aperiodic power at 10 Hz (a flat broadband shift) is positive only by Spearman, and near zero as a partial correlation.
- **Whole-scalp map, 7–12 Hz, mastoid reference:**
  - Rest: simple r −.16 to .33; partial r −.23 to .26.
  - Task: simple r −.19 to .45; partial r −.19 to .27.
  - No channel has partial p < .05. The minimum BH-FDR q is ≥ .80 everywhere.
- **Spot checks:** alpha is unrelated to initial performance (r = −.07).

### Deviations and caveats
- **Reference is near-mastoid, not true mastoid.** TP7/TP8 sit about 1 electrode position above and in front of the mastoids. The true left-mastoid site (TP9) was used for ECG. The online reference is unknown, so 2012's "record to left mastoid" step cannot be reproduced.
- **The all-channel mean excludes Cz.** It is missing in subjects 1–9, so it was left out to keep the channel set identical across subjects.
- **FOOOF used 1-Hz bins**, as in the Wang reference script. `min_peak_height` = 0.05 also follows that script.
- **The outcome is short and sparse.** There are only 3 sessions about a week apart, with about 15 min of MATB per session. The learning rate is dominated by initial performance (r = −.82) and regression to the mean. 2012 used many games within training.
- **Power:** n = 29 gives about 80% power for r = .5 but only about 35% for r = .3. Partial CIs reach up to about +.29 (primary rest) and +.43 (task all-channel), so moderate positive effects cannot be fully ruled out.
- **Process interruption:** the desktop app restarted during extraction, but the extractor (PID 51142) kept running and finished all 29 subjects. The `data/` folder is empty and features take 493 MB.

### Files (in `/Users/kylemathewson/eegLearn/eeg_replication_cogbci/round2/`)
- `PREREG2.md`
- `code/r2_cogbci_extract.py`, `code/r2_cogbci_analyze.py`
- `results/subject_table_round2.csv`: the spec columns plus task-EEG, TP10 and QC columns.
- `results/r2_correlations.csv`, `results/r2_chanmap.csv`, `results/r2_fooof_params.npz`, `results/r2_stdout.txt`
- `figures/r2_primary.png`: scatters, partial-residual plots and partial-r topomaps for rest and task.
- `figures/r2_spectra.png`: spectra for the fast vs slow thirds, mastoid vs CAR.
- `feats/`: per-recording spectra; git-ignored.
- `extract.log`
