# COG-BCI round 2 pre-registration: 2012 protocol (linked-mastoid reference)

Written 2026-10-07 15:17 MDT, before any round-2 EEG feature was extracted and before any round-2 EEG-vs-learning association was computed.

**Not blind.** Round-1 results are known to this team: with the average reference, session-1 eyes-closed frontal 8–12 Hz alpha did not predict the MATB composite slope (r = +.015, n = 29), nor did the session-1 MATB task alpha (r = −.08). Choices below are taken from `PROTOCOL2012_SPEC.md` (i.e. from the 2012 paper), not tuned on round-1 results.

## Data
- Zenodo 7413650 v4 (Hinss et al. 2023, COG-BCI), 29 subjects × 3 sessions. Whole subject zips downloaded one at a time (range requests got HTTP 429 in round 1); only session-1 EEG (`RS_Beg_EC`, `MATBeasy`, `MATBmed`, `MATBdiff`) is extracted, features computed, raw and zip deleted.
- Behaviour reused unchanged from round 1: `../results/session_scores.csv`, column `primary` (MATB composite, mean of z-scored components over Medium + Difficult levels, higher = better).

## Reference (verified from channel labels and the dataset PDF before writing this)
- Montage: Brain Products actiCap 64 / actiCHamp. Electrode 10 of the standard layout (TP9, left mastoid-adjacent) was re-purposed as the ECG lead, so **TP9 does not exist**. TP10 exists. No M1/M2. The online recording reference is not documented in the dataset description.
- **Primary reference: linked near-mastoid (TP7 + TP8)/2**, the symmetric pair the spec names as fallback when only one mastoid-site channel exists.
- If TP7 or TP8 is flagged bad in a recording (flat, or robust z > 3 of broadband log variance, the round-1 rule), that subject's mastoid-referenced value for that recording is set to NaN (not substituted).
- Exploratory: single right-mastoid reference (TP10 alone) and the common average reference (CAR, over good channels, as round 1).
- Re-referencing is applied to the continuous 0.5 Hz high-passed data before spectra.

## Predictor
- Absolute log10 power, 7–12 Hz (mean of 1-Hz Welch bins 7…12 Hz, then log10), no baseline correction.
- Spectra: as round 1: 2-s epochs, Welch (1-s Hann, 50% overlap) per epoch, epochs with robust-z > 3 broadband (1–40 Hz) log power rejected, mean over epochs.
- **Primary source:** session-1 pre-task eyes-closed rest (`RS_Beg_EC`), the round-1 primary source.
- **Secondary (reported alongside, 2012-like in-game EEG):** session-1 MATB task EEG, mean of the Medium and Difficult runs (same levels as the outcome composite; round-1 task source).
- Sites:
  - **Primary: mean over all scalp channels** = all EEG channels present in every subject, minus the reference pair TP7/TP8, minus bad channels (Cz, absent in subjects 1–9, is excluded so the set is identical across subjects): 60 channels.
  - F3 (2012's maximal site).
  - Round-1 frontal ROI: AF3, AF4, F3, F1, Fz, F2, F4.

## Outcome
- Learning rate r from composite = a + r·ln(session), sessions 1–3, OLS per subject (= round-1 `logslope`).
- Initial performance = session-1 composite.

## Primary test
- Partial correlation of all-channel 7–12 Hz power (mastoid ref, RS_Beg_EC) with r, controlling initial performance. 95% bootstrap CI (10,000 resamples, subjects resampled, partial r recomputed), two-sided p from the t distribution (df = n − 3).
- Also simple Pearson r with the same bootstrap.
- **Verdict: REPLICATED if partial r > 0 and p < .05; otherwise NOT REPLICATED.** (INCONCLUSIVE only if fewer than 15 subjects have valid data.)
- The same two tests are reported for F3 and the frontal ROI, and for the MATB-task source; these do not determine the verdict.

## Exploratory
- Same tests under the CAR and the TP10 reference.
- FOOOF 1.1 (2–40 Hz, fixed aperiodic, peak_width_limits [2, 8], max_n_peaks 6, min_peak_height 0.05 as in the Wang reference script), per subject × channel on the mastoid-referenced RS_Beg_EC spectrum; all-channel mean and F3 of: aperiodic offset, exponent, aperiodic power at 10 Hz, periodic alpha (mean flattened 8–12 Hz). Correlated (simple and partial) with r. Repeated on the task source.
- Whole-scalp topomap of simple and partial r at 7–12 Hz (mastoid ref), BH-FDR.
- Sensitivity: excluding sub-29 (session 3 at 193 days).
