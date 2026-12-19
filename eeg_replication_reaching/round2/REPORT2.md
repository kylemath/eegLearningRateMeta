> Saved by the main session verbatim from the reaching round-2 team's hand-back (subagents cannot write report files).

**Verdict: NOT REPLICATED.** Under the 2012 protocol (linked mastoids, absolute log10 power at 7–12 Hz, all-channel mean, pre-experiment rest), alpha did not predict the learning rate in the EEG-VML reaching dataset. Controlling for initial performance, the partial r was −.074, 95% bootstrap CI [−.44, +.25], p = .68, n = 34. The simple r was −.108 [−.39, +.19], p = .54. The 2012 values (partial .39, simple .46) are above both upper CI limits.

## Process note
- The desktop-app restart interrupted my session but not the extractor (PID 5273). It ran to completion: all 34 subjects extracted, 0 errors, `data/` empty (all raw .mat deleted).
- I checked every `feats/*.npz` for integrity: all required keys present and finite pre-rest spectra.
- The analysis was then run once, end to end.

## Pre-registration
- `PREREG2.md` was written at 2026-10-07 15:17 MDT, before any round-2 association was computed.
- It says explicitly that it is **not blind**: the round-1 results (CAR frontal alpha r = −.17) were already known.
- Design choices come from PROTOCOL2012_SPEC. The behavioural outcome and EEG source are kept identical to round 1, so only the reference, band and channel set change.

## Reference: how linked mastoids were built
- `channels.csv` has 120 channels, including TP9 and TP10. **TPP9h is not in the list.** It is the implicit recording reference (zero), and TPP10h does not exist in this montage.
- So I used the spec's first option, linked mastoids = **(TP9 + TP10)/2**: x_LM = x − (TP9 + TP10)/2, both channels as recorded against TPP9h.
  - The lead's suggested "(0 + TPP10h)/2" could not be computed. (TP9+TP10)/2 is the true mastoid pair, and TP9 sits right next to the TPP9h reference.
  - As expected, raw TP9 alpha power is tiny (it is near the reference), while TP10 is about the size of Fz.
- TP9 and TP10 were never flagged bad. The pre-specified TP7/TP8 fallback was not needed, so all 34 subjects use (TP9+TP10)/2.
- Re-referencing was done on the continuous 0.5 Hz high-passed signal, before Welch.
- TP9 and TP10 are left out of every channel mean and map, under both references. That leaves 118 channels minus bad ones.
- As a check, the CAR spectra recomputed in round 2 are bit-identical to round 1's.

## Design
- **EEG:** the 5-min eyes-open `preExperimentRest`, as in round 1.
  - Welch with 2-s Hann windows, 1-s step, 0.5 Hz bins.
  - Round-1 rules for bad windows and bad channels. The same window mask is used for both references.
- **Predictor:** absolute log10 of mean power over 7–12 Hz, per channel, then averaged.
- **Learning rate (lr_log):** the per-subject OLS slope r in −ln NARJ = a + r·ln(trial), trials 1–100.
  - Uses the paper's 3-SD trial trimming.
  - Taken unchanged from round 1.
- **Initial performance:** the mean of trials 1–10.
- **Test:** partial r controlling initial performance (t-test with n − 3 df), and simple r, each with a bootstrap CI from 10,000 resamples.

## Primary and secondary results (n = 34 for all)

| Predictor (7–12 Hz, absolute log10) | partial r [95% CI], p | simple r [95% CI], p |
|---|---|---|
| **All channels, linked mastoids, pre-rest (PRIMARY)** | **−.07 [−.44, .25], .68** | **−.11 [−.39, .19], .54** |
| F3, linked mastoids | −.06 [−.44, .30], .75 | −.10 [−.39, .22], .59 |
| Frontal ROI (AF3/AF4/F3/F1/Fz/F2/F4), linked mastoids | −.07 [−.44, .28], .70 | −.10 [−.39, .21], .57 |
| All channels, CAR (exploratory) | −.10 [−.47, .22], .59 | −.13 [−.39, .16], .48 |
| F3, CAR | −.14 [−.52, .20], .44 | −.18 [−.45, .13], .31 |
| Frontal, CAR | −.15 [−.51, .17], .41 | −.18 [−.44, .11], .32 |
| Block-1 trial baseline, all channels, linked mastoids | −.04 [−.36, .28], .84 | −.06 [−.33, .24], .72 |
| Block-1 trial baseline, F3, linked mastoids | −.06 [−.37, .27], .74 | −.08 [−.36, .25], .66 |
| Block-1 trial baseline, frontal, linked mastoids | −.06 [−.36, .27], .74 | −.05 [−.33, .26], .77 |
| Block-1 trial baseline, all channels, CAR | −.06 [−.37, .24], .73 | −.09 [−.34, .21], .62 |
| Block-1 trial baseline, frontal, CAR | −.10 [−.40, .19], .56 | −.12 [−.37, .18], .52 |
| 8–12 Hz, all channels, linked mastoids (robustness) | −.08 [−.45, .26], .67 | −.10 [−.39, .21], .58 |
| 8–12 Hz, F3 / frontal, linked mastoids | −.08 / −.09 | −.09 / −.09 |

- Spearman ρ for the primary is −.13.
- Robust-z exclusion removes nobody, so the sensitivity check equals the primary.
- Initial performance strongly predicts the learning rate: r = −.63. Subjects who start worse improve more.
- Post-task rest (after learning, descriptive only): partial r = −.20 for all channels and −.15 for F3.

## Exploratory results
**FOOOF** (2–40 Hz, fixed aperiodic, peak widths [2, 8], max 6 peaks, min height 0.05; linked-mastoid pre-rest; median R² = .986). None is significant. Values are partial r / simple r:

| Parameter | All channels | F3 |
|---|---|---|
| Aperiodic offset | +.11 / +.04 | +.08 / .00 |
| Aperiodic exponent | +.16 / +.07 | +.13 / +.05 |
| Aperiodic power at 10 Hz | −.14 / −.07 | −.14 / −.12 |
| Periodic alpha | +.01 / −.05 | +.02 / +.01 |

- Offset and exponent are highly correlated (r = .91).
- Under CAR the parameters are equally null: all |partial r| ≤ .20, smallest p = .27.
- So there is no flat-shift, 1/f-slope or alpha-specific signal to decompose.

**Whole-scalp map, 7–12 Hz, linked mastoids:**
- Simple r ranges from −.37 to +.11; the largest |r| is at Iz. 107 of 118 channels are negative.
- The smallest uncorrected p is .03, but the smallest BH-FDR q is .98 and the smallest max-permutation p is .21.
- Partial r ranges from −.26 to +.04 (smallest q = .98).
- Under CAR: r ranges from −.33 to +.13, smallest q = .85.

## Checks
- Linked-mastoid and CAR all-channel alpha are almost the same variable across subjects (r = .99). F3 and the frontal ROI agree at r = .96.
  - Re-referencing raises absolute power (mean log10 0.23 vs −0.02 for all channels) but hardly changes the ranking of subjects.
  - So the reference cannot rescue the effect in this dataset.
- Split-half reliability of the predictor is .998.
- Pre-rest vs block-1 trial baseline: r = .88. Pre-rest vs post-rest: r = .88.
- Alpha rose after the task, as in round 1 and the original paper: +0.070 log10, p = .004.
- Clean rest windows: median 270 per subject (minimum 151). Block-1 baseline trials kept: median 46 (minimum 35).
- Power at n = 34: .62 for partial r = .39, .78 for .46, and .40 for .30.

## Deviations
1. The mastoid pair is (TP9+TP10)/2, not "(0+TPP10h)/2", because TPP10h does not exist.
2. TP9 and TP10 are excluded from the "all scalp channels" mean under both references.
3. The practice unit is trials 1–100 with a ln(trial) fit. These are reaching attempts over about 30 minutes, not Space Fortress games over sessions, as in round 1.
4. Block-1 trial-baseline spectra use 2-s Welch windows on the 5-s segments (0.5 Hz bins), not round 1's 1-s windows.
5. The FOOOF parameters in `subject_table_round2.csv` are from the linked-mastoid spectra. CAR versions are in the full table.

## Caveats
- The pre-registration was not blind.
- The task differs greatly from the original: reaching smoothness saturates within about 40 trials. Learning rate is dominated by how much room to improve each subject had (r = −.63 with initial performance), which the partial correlation removes.
- n = 34 has only .62 power for the 2012 partial r of .39. Even so, the observed estimates are slightly negative, and the CI upper limits (.25 partial, .19 simple) exclude the 2012 values.
- Performance is −ln NARJ recomputed from the trajectories; the on-screen score is not stored.

## Files
Everything is in `/Users/kylemathewson/eegLearn/eeg_replication_reaching/round2/`:
- `PREREG2.md`
- `code/r2_reaching_extract.py`: range-request download, linked-mastoid and CAR spectra, then deletes the raw files
- `code/r2_reaching_analyze.py`
- `results/subject_table_round2.csv`: the spec's columns, 34 rows
- `results/subject_table_round2_full.csv`, `results/correlations_round2.csv`
- `results/chanmap_alpha712_lm.csv`, `results/chanmap_alpha712_car.csv`
- `results/fooof_params_round2.npz`, `results/checks_round2.txt`, `results/analysis_stdout_round2.txt`
- `figures/primary_round2.png`, `figures/chanmap_round2.png`, `figures/spectra_round2.png`
- `feats/` (136 MB, git-ignored), `extract.log`

The raw data were all deleted; `data/` is empty.
