> Saved by the main session verbatim from the surgical team's hand-back (subagents cannot write report files).

**Verdict: NOT REPLICATED** (pre-registered rule: p > .05 and the 95% CI excludes r = .5). This is a weak test: n = 20, an unreliable outcome (Cronbach α = .06 across tasks) and poor EEG export quality. Read it as "no support, low sensitivity".

### Primary result (PREREG.md + Amendment 1, both written before any EEG–learning association)
- **Test:** relative frontal alpha, log10(8–12 / 1–40 Hz), from attempt-1 task EEG averaged over three tasks, vs. the mean task-wise z-scored learning slope (≥3 attempts).
- **Result:** r = −0.20, 95% bootstrap CI [−0.63, 0.27], p = .39, n = 20. Spearman ρ = −.27, p = .25.
- **Regression (standardized):**
  - with baseline: β_alpha = −.04, p = .88;
  - adding log10(1 + RAS hours): β_alpha = −.03, p = .91;
  - adding age: β_alpha = −.11, p = .70;
  - novice-vs-trained level instead: β_alpha = −.04, p = .88.
- **Baseline:** alpha correlates with baseline (r = .45, p = .045), and baseline correlates with slope (r = −.38).
- **Pre-registered absolute alpha (scaling-confounded):** r = +.07, p = .78.

### Dataset (verified)
- **Source:** PhysioNet `eeg-eye-gaze-for-fls-tasks` 1.0.0 (doi 10.13026/kyjw-p786). Open access; all 315 EDFs (7.6 GB) downloaded from the open S3 mirror, SHA256 verified.
- **Design:** 25 participants, 3 FLS tasks (peg transfer GOALS 5–25, pattern cut GOALS 5–25, suturing OSATS 8–40). Most did 5 attempts; participants 6, 7, 11, 12 and 22 did 2.
- **Learning:** mean slopes per attempt were peg +0.67, cut +0.31, suture +0.75 (all p < .001); scores rise about 1–2 points over 5 attempts. 5 of 57 subject-tasks started at ≥90% of the maximum.
- **EEG:** AntNeuro, 124 EEG channels + 2 EOG, 500 Hz, CPz reference. One EDF per attempt, median 179 s. No rest recording. Header dates are export stamps; the paper implies a single visit.
- **Score table:** misaligned in 111 rows; scores were keyed by EEG file name.
- **Experience:** taken from Shafiei 2023 Table 1, with an assumed ID mapping.
- **Shafiei 2023 overlap:** the same slope definition and first-attempt EEG, but network metrics rather than alpha power, with selection-prone models.

### EEG quality and Amendment 1
- Scaling differs 10–1000× within a subject. There are two export regimes (172 of 315 files raw-like), constant within a participant.
- The primary predictor was therefore switched to relative band power, with quantisation/amplitude channel QC and a frontal fallback (6 of 75 files).
- Relative alpha is reliable: split-half .998, α across tasks = .91; posterior > frontal (p = .014); unrelated to regime (r = −.07).

### Exploratory results
| analysis | r | p |
|---|---|---|
| frontal delta | +.39 | .09 |
| posterior alpha | −.14 | .58 |
| mu | +.01 | .96 |
| alpha 7–13 Hz | −.18 | .44 |
| Fz | −.11 | .68 |
| peg-transfer first attempt only | −.38 | .11 |
| log-attempt slope | −.20 | .40 |
| last − first | −.23 | .34 |
| headroom-normalised gain | +.03 | .89 |
| completion-time slope | +.14 | .57 |
| raw slope: peg / cut / suture | +.09 / −.40 / −.01 | .70 / .09 / .96 |
| n = 25 including 2-attempt subjects | −.17 | .42 |
| raw-like regime / filtered-like regime | −.15 / −.27 | .65 / .52 |
| excluding near-ceiling starters | −.14 | .61 |
| pre-med / trained | +.22 / −.52 | .53 / .15 |
| experience vs slope | −.12 | .61 |

- **Channel maps:** no channel survives FDR (alpha min q = .96, delta min q = .38).
- **Secondary da Vinci (same 25 people, 72 first-attempt files):**
  - alpha vs try-2 minus try-1 gain: r = +.23 [−.16, .58], p = .29, n = 24; β_alpha with baseline = −.01;
  - FLS alpha vs RAS gain: r = −.19;
  - alpha across datasets: r = .53 (p = .007); learning across datasets: r = −.20; gain reliability: SB = .19.

### Power and reliability
- Power at n = 20: .62 for r = .5, .25 for r = .3; minimum detectable r = .59.
- Outcome Cronbach α = .06 (inter-task slope r = .10, .01, −.11), which caps the observable r far below .5.

### Deviations
- Relative rather than absolute alpha.
- QC rule and frontal fallback.
- No Oz; delta 1–4 Hz.
- First-attempt EEG averaged across tasks, because task order is unknown.
- Scores keyed by EEG file name; experience mapping assumed.
- `slope` in z units, `n_units` = total attempts, 2-attempt subjects NaN; RAS rows in a separate `subject_table_ras.csv`.

### Caveats
- Within-visit learning over minutes, small gains, ceiling and regression to the mean.
- Expert-heavy sample.
- Movement-laden task EEG.
- Inconsistent export, uneven channel coverage.
- n = 20; effects with r < .5 are not excluded.

### Files and run order
`PREREG.md` (with timestamped Amendment 1), `code/` (`00_download`, `00b_download_ras`, `01_extract fls`, `01_extract ras`, `02_analyze`, `03_checks`), `results/` (`subject_table.csv`, `subject_table_ras.csv`, `correlations.csv`, `correlations_ras.csv`, `checks_stdout.txt`), `figures/primary_scatter.png`. Raw data (8.4 GB) are in `data/` (git-ignored).
