> Saved by the main session verbatim from the Forenzo round-2 team's hand-back (subagents cannot write report files).

**Verdict: NOT REPLICATED.** Primary result: partial r = +0.03 (p = .89, n = 25). The rule needed partial r > 0 with p < .05.

**Read the reference caveat first.** The M1/M2 channels in this dataset are not usable mastoid EEG. Following the spec's own fallback, the primary reference is linked TP7/TP8, not (M1+M2)/2. The literal M1/M2 result is also null (see below).

## Primary test (pre-registered in PREREG2.md, with Amendment 1)
- **Predictor:**
  - Absolute log10 power at 7–12 Hz, with no baseline correction.
  - EEG: day-1, the 1 s blank gap before each cue, across all 18 day-1 runs (about 445 trials per subject).
  - Reference: (TP7+TP8)/2, applied to the continuous data after a 0.5 Hz high-pass.
  - Value: mean over 58 scalp channels (the 64 labelled channels minus M1, M2, CB1, CB2, TP7, TP8; bad channels excluded).
  - Channel and trial rejection are the same as round 1.
- **Outcome:** learning rate r from a within-condition fit, PVC = a_cond + r·ln(day), over days 1–5.
  - This is round 1's `slope_log`; it matches it to within 1e-14.
- **Initial performance:** day-1 PVC, the mean of the six day-1 condition cells.

| Analysis | n | Partial r (95% CI) | p | Simple r (95% CI) | p |
|---|---|---|---|---|---|
| **PRIMARY: all-channel mean, pre-cue, TP7/TP8 reference** | 25 | **+0.030** (−0.41, +0.47) | .89 | +0.039 (−0.38, +0.44) | .85 |
| F3 | 24 | +0.17 (−0.40, +0.63) | .44 | +0.19 | .38 |
| Round-1 frontal ROI (AF3, AF4, F3, F1, FZ, F2, F4) | 25 | +0.22 (−0.35, +0.63) | .31 | +0.22 | .28 |

- CIs are bootstrap, 10,000 resamples. The 2012 values for comparison are partial r = .39 and simple r = .46.
- Spearman ρ for the primary is −0.05.
- Day-1 PVC barely correlates with the predictor (r = .17) or with the learning rate (r = .06).

## Whole-run (continuous) day-1 spectrum
- **Method:**
  - Same reference and filter.
  - 1 s Hann segments with a 500 ms hop, covering each whole day-1 run (about 8,400 segments per subject).
  - Segments with |robust z| > 3 in broadband (1–40 Hz) log power were dropped.
- It correlates r = .81 with the pre-cue predictor.

| Region | Partial r (95% CI) | p | Simple r | p |
|---|---|---|---|---|
| All channels (TP7/TP8 reference) | +0.20 (−0.17, +0.52) | .34 | +0.21 | .32 |
| F3 | +0.32 | .14 | — | — |
| Frontal ROI | +0.36 (−0.05, +0.67) | .093 | +0.36 | .085 |

These are positive and closer in size to 2012, but none reaches p < .05.

## Why the reference is TP7/TP8 (Amendment 1)
Amendment 1 was written at 15:22 MDT, after a data check and before any association was computed. M1/M2 are present in the files but do not behave like EEG.

Per-run diagnostics, as medians per subject across all 25 subjects:
- **Correlation with the neighbouring channel (8–12 Hz):** M1 with TP7 r = .02 (range −.25 to .10); M2 with TP8 r = .01. The largest |r| between M1 or M2 and any scalp channel was ≤ .27. A real mastoid, recorded against a near-vertex reference, would correlate strongly with TP7/TP8.
- **Flat or noisy in every subject:**
  - Both M1 and M2 flat (SD under 2 µV): 11 subjects.
  - Both noisy (SD 100–1,400 µV, versus about 10 µV at TP7/TP8): 8 subjects.
  - M1 noisy and M2 flat: 6 subjects.
- **Pre-registered robust-z rule:** it flags M1/M2 in a median of 17 and 13 of 18 runs. That rule's own fallback is TP7/TP8.
- **Effect of using them anyway:** (M1+M2)/2 would add a large, subject-specific signal unrelated to the brain to every channel.
- **TP7/TP8 health:** never flagged, in any subject or run, so every subject used TP7/TP8 (`reference_used`).

## Exploratory (about 30 tests, uncorrected)
- **Literal (M1+M2)/2 reference:** pre-cue all-channel partial r = −0.08 (p = .71); whole-run all-channel partial r = −0.04. Null, as expected given the channel quality.
- **Average reference:**

  | Source | Region | Partial r | p |
  |---|---|---|---|
  | Pre-cue | All channels | +0.02 | .94 |
  | Pre-cue | F3 | +0.09 | — |
  | Pre-cue | Frontal | +0.15 | — |
  | Whole-run | All channels | +0.15 | — |
  | Whole-run | Frontal | +0.24 | .26 |

  The linked-temporal reference gives slightly larger frontal values than the average reference, but every one is non-significant.
- **Linear-day slope instead of ln(day):** primary partial r = +0.03; whole-run +0.18.
- **FOOOF** (pre-cue, TP7/TP8 reference, 2–40 Hz, fixed aperiodic; median fit R² = .95):

  | Parameter | Region | Partial r (95% CI) | p |
  |---|---|---|---|
  | Aperiodic offset | All channels | +0.44 (+0.11, +0.70) | .031 |
  | Aperiodic exponent | All channels | +0.38 (+0.07, +0.66) | .066 |
  | Aperiodic power at 10 Hz | All channels | +0.02 | .94 |
  | Periodic alpha (flattened 8–12 Hz) | All channels | −0.02 | .93 |
  | Offset, exponent, aperiodic 10 Hz, periodic alpha | F3 | +0.04 to +0.20 | all n.s. |

  - Offset and exponent move together, and the aperiodic power at 10 Hz is flat. So the hint is a steeper 1/f with more low-frequency power, not alpha.
  - This is one uncorrected hit among about 30 tests and should not be over-read.
- **Scalp map** (7–12 Hz, TP7/TP8 reference, 55 channels):
  - Simple r runs from −0.25 to +0.51; partial r from −0.25 to +0.56.
  - The only nominal hit is AF4 (partial r = .56, p = .025). AF3 is next at .38 (p = .14).
  - BH-FDR minimum q = .995, so nothing survives. Only 44% of channels have a positive partial r, so the effect is not broad.

## Dataset as verified (this round)
- **What was fetched:**
  - From KiltHub/figshare 23677098 (CC BY 4.0), only the 18 day-1 runs per subject: `Session1_LR_*` and `Session1_UD_*`, 9 each. The 2D "Session1" files are day 3 and were excluded.
  - Fetched by HTTP range requests on each zip member (central directory read remotely), inflated, CRC-checked, processed, then deleted. Total download was about 20 GB, versus 94 GB for the full zips.
- **Completeness:** all 25 subjects × 18 runs were extracted, with 448–450 trials per subject. `data/` is empty and features take 323 MB.
- **Interruption check:** the extractor survived the app restart (same PID; all 25 logged "ok", no errors). Afterwards I checked each feature file: 18 runs (9 LR, 9 UD), session 1 only, the correct subject ID, and finite spectra.
- **Consistency with round 1:** the average-reference pre-cue spectra reproduce round 1 exactly (Subject01 F3 alpha 1.08878 in both).
- **Subject10:** carries a very large common-mode signal on the recorded reference (median channel SD 578 µV; TP7–TP8 r = .998). Re-referencing removes it, and its re-referenced alpha is ordinary.
- **Behaviour:** reused from round 1 (`cell_pvc.csv`).

## Deviations
1. **Reference:** linked TP7/TP8 instead of linked M1/M2, because M1/M2 are flat or noise in every subject (spec fallback, Amendment 1). TP7/TP8 are excluded from channel means, which drops the all-channel set from 60 to 58 channels.
2. **Not blind:** the round-1 nulls were known before this round (stated in PREREG2). The M1/M2 amendment was made after inspecting raw channel quality in two subjects, not outcome data.
3. **Column naming:** `alpha_*_mastoid` in the subject table holds the TP7/TP8 values. The literal M1/M2 values are in `alpha_*_m1m2`.
4. **Whole-run segment rejection:** defined once on the TP7/TP8-referenced data and applied to all references.

## Caveats
- **Low power:** n = 25 gives about 50% power for partial r = .39.
- **Weak outcome:** very little group learning, the task changes from 1D to 2D on day 3, the 1D tasks hit ceiling, and day 1 is both the predictor day and part of the slope.
- **Task EEG only:** there is no rest recording.
- **Alpha is the BCI control signal** in this task.

## Files (in /Users/kylemathewson/eegLearn/eeg_replication_forenzo/round2/)
- `PREREG2.md`: written 15:17 MDT; Amendment 1 at 15:22, before any association.
- `code/r2_forenzo_extract.py`, `code/r2_forenzo_analyze.py`
- `results/subject_table_round2.csv`: the spec columns plus CAR, M1/M2, whole-run, F3 FOOOF, linear slope and M1/M2 diagnostic columns.
- `results/correlations_round2.csv`, `results/chanmap_round2_tp.csv`, `results/analysis_stdout.txt`
- `figures/primary_scatter_round2.png`, `figures/chanmap_round2.png`, `figures/spectra_by_reference.png`
- `feats/` (git-ignored), `.gitignore`, `extract.log`
