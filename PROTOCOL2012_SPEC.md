# Round 2: re-test with the 2012 protocol (written 2026-10-07, after round 1 results were known)

Round 1 (`COMMON_SPEC.md`) used the average reference. The original paper (Mathewson et al. 2012, Psychophysiology 49:1558) recorded against the left mastoid and re-referenced to the AVERAGE OF BOTH MASTOIDS. An average reference removes the scalp-wide component, which is the "broad" part of the original effect. This round follows the 2012 protocol as closely as each dataset allows. Its choices are taken from the paper, not from round 1 results, but it is NOT blind: say so in PREREG.

## Primary test
- **Reference:** linked mastoids. Use (M1+M2)/2 or (TP9+TP10)/2; with only one, use the nearest pair, e.g. TP7/TP8 or TPP9h/TPP10h. Document which.
  - If no mastoid or near-mastoid channels exist, use the recorded reference and say so.
- **Channels:** spectra are computed from re-referenced continuous/epoched data, not by re-referencing power.
- **Predictor:** absolute log10 power at 7–12 Hz, no baseline correction, from session-1 EEG.
  - Use the same EEG source as round 1 (the team's round-1 primary source), unless task EEG during early practice is available and matches 2012 better.
  - Report at **F3** (2012's maximal site) and the **mean over all scalp channels**. Primary = all-channel mean, because the original effect was broad.
  - Also report the round-1 frontal ROI (AF3/AF4/F3/F1/Fz/F2/F4).
- **Outcome:** the 2012 learning rate, r from performance = a + r·ln(practice unit), per subject. Use the same practice units as round 1.
- **Test:** partial correlation of predictor and learning rate controlling initial performance (the 2012 primary, r = .39), plus the simple r (2012: r = .46).
  - 95% bootstrap CI, 10,000 resamples.
  - Verdict rule: REPLICATED if the partial r > 0 and p < .05.

## Exploratory
- **Same tests under the average reference**, for direct comparison.
- **Spectral parameterization** (FOOOF 1.1 in the venv; 2–40 Hz, fixed aperiodic, peak_width_limits [2, 8], max_n_peaks 6). For the all-channel mean and F3, correlate learning rate with:
  - aperiodic offset;
  - aperiodic exponent;
  - aperiodic power at 10 Hz;
  - periodic alpha (mean flattened 8–12 Hz).

  This tests whether the effect is a flat shift, a 1/f slope change, or alpha-specific. See `eeg_replication_wang/code/06_fooof.py` for the reference implementation.
- **Whole-scalp map** of r at 7–12 Hz under the mastoid reference.

## Outputs (in `<team folder>/round2/`)
- `PREREG2.md` (written before computing associations), `code/`, `results/subject_table_round2.csv`, `figures/`.
- **Subagents cannot write REPORT files:** return the full report text in the final message.
- **`subject_table_round2.csv` columns:**
  `dataset, subject, lr_log, init_perf, alpha_all_mastoid, alpha_F3_mastoid, alpha_frontal_mastoid, alpha_all_car, ap_offset_all, ap_exponent_all, ap_at10_all, periodic_alpha_all, reference_used`

## Rules
- Same as `COMMON_SPEC.md`.
- Stream raw data and delete after extraction. Keep at least 200 GB free.
- Never `pkill` by pattern; stop processes only by PID, and use unique script names, e.g. `r2_<team>_extract.py`.
