> Saved by the main session verbatim from the Kim round-2 team's hand-back (subagents cannot write report files).

**Verdict: NOT REPLICATED.** Session-1 eyes-open rest 7–12 Hz power, averaged over all scalp channels under a linked near-mastoid (TP7/TP8) reference, gives partial r = +0.105 [95% bootstrap CI −0.18, +0.42], p = .57, n = 33 (controlling initial performance), and simple r = +0.04 [−0.21, +0.32], p = .82. The 2012 values were partial r = .39 and simple r = .46. Both are inside the upper end of the CI, so they are not excluded at the 95% level.

The brief's premise about M1/M2 was wrong. They are not in the raw .mat files, so the linked-mastoid reference could not be used. The protocol's near-mastoid fallback, linked TP7/TP8, was used instead.

# Round 2 (2012 protocol): Kim et al. 2022 BCI dataset (figshare 21644429)

## Primary result (PREREG2.md written 2026-10-07 15:20 MDT, before any round-2 association)
- **Predictor:** absolute log10 Welch power at 7–12 Hz, session-1 eyes-open RestingState (the round-1 primary source), linked TP7/TP8 reference, averaged over 58 scalp channels.
  - Excluded channels: TP7/TP8 (the reference) and CB1/CB2.
  - No baseline correction and no relative power.
- **Outcome:** lr_log = r from PVC = a + r·ln(run index), per subject over the 24 runs (session 1 = runs 1–12, session 2 = runs 13–24). There is no task term, as the brief specified.
  - init_perf = mean PVC of the first 6 runs.
  - Behaviour is reused unchanged from round-1 results/run_pvc.csv.
- **Sample:** n = 33, the same as round 1. S06, S15, S25 and S31 are excluded because they lack two reliable sessions.
- **Results:**
  - Partial r(alpha_all_mastoid, lr_log | init_perf) = **+0.105 [−0.181, 0.418], p = .569** (df = n−3).
  - Simple r = +0.042 [−0.208, 0.320], p = .816. Spearman ρ = .04.
  - CIs are percentile bootstraps with 10,000 resamples, recomputing the partial r in each.
- **Verdict:** the rule is partial r > 0 and p < .05, so this is NOT REPLICATED.
- **Behaviour:** lr_log mean = 1.46 pp per ln-unit (SD 5.77; vs 0, p = .16). r(lr_log, init_perf) = −.43, a ceiling / regression-to-the-mean pattern. r(lr_log, round-1 linear slope) = .88.

## Secondary: F3, the frontal ROI and session-1 ITI (linked TP7/TP8)
| predictor | n | partial r [95% CI] | p | simple r [95% CI] | p |
|---|---|---|---|---|---|
| Rest, all-channel (PRIMARY) | 33 | .105 [−.18, .42] | .57 | .04 [−.21, .32] | .82 |
| Rest, F3 | 31 | .101 [−.16, .37] | .60 | .12 [−.12, .38] | .53 |
| Rest, frontal ROI (AF3/AF4/F3/F1/Fz/F2/F4) | 33 | .119 [−.14, .41] | .52 | .11 [−.13, .36] | .56 |
| Session-1 ITI, all-channel | 33 | .172 [−.14, .50] | .35 | .19 [−.11, .50] | .30 |
| Session-1 ITI, F3 | 31 | .343 [.09, .61] | .064 | .365 [.13, .60] | .043 |
| Session-1 ITI, frontal ROI | 33 | .335 [.08, .60] | .061 | .358 [.12, .59] | .041 |

- F3 was flagged bad in 2 subjects for rest (S04, S35) and 2 for ITI (S04, S09), hence n = 31.
- **Session-1 ITI** (2 s pre-cue windows from all 300 session-1 trials) shows a frontal effect close to 2012's size (partial r ≈ .34, simple r ≈ .36).
  - The partial p is .06. The simple p is about .04, and the bootstrap CIs exclude 0.
  - These are secondary and uncorrected. They repeat the round-1 ITI finding (round 1: r = .34 under CAR), so they are not independent new evidence.

## Exploratory
**Average reference (CAR excluding CB1/CB2), same tests:**
- Rest, all-channel: partial .118 (p = .52), simple .04.
- Rest, F3: partial .130 (p = .48). Rest, frontal: partial .146 (p = .43).
- ITI, all-channel: partial .242 (p = .18). ITI, F3: .319 (p = .076). ITI, frontal: .294 (p = .10).
- The reference barely matters for rest: r(alpha_all_mastoid, alpha_all_car) = .99 across subjects.
- The "broad scalp-wide component removed by CAR" explanation does not rescue the effect here.
- Recorded (online) reference: rest all-channel partial .094, simple −.003.

**FOOOF 1.1** (mastoid rest spectra, 2–40 Hz, fixed aperiodic, peak_width_limits [2, 8], max_n_peaks 6, min_peak_height .05; median R² = .95, min .46). All results are null.

| parameter | all-channel: partial r (p) | all-channel: simple r | F3: partial r (p) | F3: simple r |
|---|---|---|---|---|
| aperiodic offset | .05 (.80) | .16 | .20 (.29) | .31 (p = .09) |
| aperiodic exponent | .04 (.85) | .09 | .21 (.27) | .29 |
| aperiodic power at 10 Hz | .00 (.997) | .05 | .01 | .08 |
| periodic alpha 8–12 Hz | .13 (.49) | −.01 | .10 | −.01 |

- The data give no support for a flat shift, a 1/f slope change, or an alpha-specific effect.

**Whole-scalp map, 7–12 Hz, linked TP7/TP8:**
- Rest partial r ranges from .01 to .22 across all 58 channels, all positive but small. The maximum is at POz (.22, p = .23).
  - 0 of 58 channels have p < .05. Min FDR q = .89; max-|r| permutation p = .73 (5000 permutations).
- ITI partial r ranges from .00 to .40. The maximum is at F5 (.40, p = .023), with a bilateral frontal/frontolateral cluster.
  - 2 of 58 channels have p < .05. Min q = .68; max-permutation p = .19. Nothing survives correction.

**Sensitivity (primary predictor):**
- lr_log with an LR/UD task term: partial .17 (p = .35).
- 8–12 Hz band: partial .13 (p = .49).
- Excluding subjects with TP7/TP8 flagged bad: none were flagged, so this is identical to the primary.
- Adding the single-session subjects (12-run ln slope, n = 37): partial .10 (p = .55).

**Predictor intercorrelations:**
- Rest vs ITI all-channel alpha: r = .82.
- Primary alpha vs periodic alpha: .60. Vs aperiodic power at 10 Hz: .54.
- init_perf vs alpha: .12 (n.s.).

## Dataset and verification
- **M1/M2 are not available.** The brief said they were in the raw .mat files. I re-downloaded S01_RestingState.mat and S01_Session1.mat: both have 62 channels.
  - EEG.data is 62 × 302,960. Every BCI.data{i} is 62 × N.
  - The README states that M1, M2, VEO, HEO, EKG and EMG "were not used for recording". They appear only in the 68-channel .loc file.
  - Round 1 therefore did not drop them; they never existed in the data.
- **Reference used:** per PROTOCOL2012_SPEC's fallback, the nearest pair, linked TP7/TP8.
  - These sit directly next to M1/M2 in the .loc file (polar angle 108° vs ~99°).
  - The reference was applied to the continuous rest time series, or to each ITI trial, before Welch. Power was never re-referenced.
  - The online recording reference is undocumented.
- **Files re-downloaded:** 37 RestingState + 36 Session1 (about 22 GB), streamed (download, extract, delete). The raw data are deleted; feats/ holds 436 MB and is git-ignored.
  - Session-2 behaviour was reused from round 1.
  - Extraction check: CAR 8–12 Hz frontal alpha reproduces round 1 exactly (r = 1.0000).
- **Processing** (same as round 1 except the reference):
  - 0.5 Hz zero-phase Butterworth high-pass.
  - Rest: 2 s epochs. Welch: 1 s Hann, 50% overlap, 1 Hz bins.
  - Stieger robust-z rejection of channels and epochs.
  - Mean of 149 rest epochs and 296 ITI trials kept.
  - Mean bad scalp channels under the mastoid reference: 3.2 for rest (max 11) and 4.7 for ITI. This is more than the 1.6 under CAR, because the mastoid reference makes high-power frontopolar and edge channels stand out.

## Deviations
1. **Reference:** linked TP7/TP8 instead of linked M1/M2, because M1/M2 were not recorded. This is the protocol's fallback.
2. **Not blind:** round-1 results were known, as declared in PREREG2.
3. **Channel set:** "all scalp channels" excludes TP7/TP8 (the reference) and CB1/CB2. The same 58 channels are used for the CAR comparison.
4. **lr_log has no task term:** as the brief specified. The task-term version is reported as a sensitivity check.
5. **Figure crash fixed and re-run:** the first full run crashed in the figure code only (a NaN at F3 in the scatter fit), after every statistic had been computed.
   - I fixed it and re-ran with the same seed. All statistics were identical.
   - This is logged in PREREG2.md under "Run log".
6. **Missing figure:** the "alpha_all_car" column is the rest CAR all-channel mean; the CAR results have no separate figure.

## Caveats
- **Low power and wide CIs.** n = 33 gives power of about .37 to detect r = .39 at α = .05. The CI [−.18, .42] cannot exclude the 2012 partial r (.39), and only just reaches the simple r (.46).
- **The near-mastoid sites are not true mastoids.** TP7/TP8 are temporal scalp sites and pick up temporal and muscle activity.
  - This still hardly changes the rest predictor relative to CAR (r = .99), so the reference is not the reason for the null result.
- **The task-embedded ITI frontal alpha keeps a moderate positive association** (about .34–.36, p ≈ .04–.06) under both references.
  - It is secondary, already seen in round 1, not FDR-corrected, and has a frontolateral topography in which EMG cannot be ruled out (no ICA).
- **Different paradigm from 2012.** The task is a motor-imagery BCI in which alpha/mu is the control signal. Learning was modest (lr_log is not significantly above 0, p = .16). Initial performance is near ceiling for the LR task. There is a 20-minute meditation or control intervention mid-session.

## Files (all under /Users/kylemathewson/eegLearn/eeg_replication_kim/round2/)
- PREREG2.md
- code/r2_kim_extract.py and code/r2_kim_analyze.py
- results/subject_table_round2.csv: spec columns plus extras (ITI, CAR, raw reference, 8–12 Hz, F3/frontal variants, FOOOF F3, QC)
- results/correlations_round2.csv
- results/chanmap_rest_mastoid_a712.csv and results/chanmap_iti_mastoid_a712.csv
- results/analysis_round2_stdout.txt and results/run_log.txt
- figures/round2_primary.png (partial-residual scatters plus topomaps)
- figures/round2_spectra_fooof.png (spectra, partial r by frequency for mastoid vs CAR, FOOOF parameter CIs)
- .gitignore (data/, feats/, logs)
