# Does first-session EEG alpha predict learning rate? Replication summary (2026-10-07)

**Target.** Mathewson, Maclin et al. (2012, Psychophysiology, Space Fortress) found that frontal alpha power in the first session predicted the slope of later learning, at r ≈ .5. The power was absolute (not baseline-corrected), and any first-session EEG counted.

**Method.** Seven open datasets were tested, each by its own team. Each team pre-registered its analysis before computing any EEG–learning association, following `COMMON_SPEC.md`. The predictor was absolute log10 8–12 Hz power over AF3/AF4/F3/F1/Fz/F2/F4 with an average reference. The outcome was each person's learning slope.

## Bottom line
- **No dataset showed the original effect in a clean form.** Six of the seven primary tests were NOT REPLICATED. The one positive result (Wang) has serious confounds.
- **BCI-only pool.** Pooling the four BCI datasets from Bin He's lab on an identical inter-trial alpha measure gave a small positive effect: r = +.21 [.01, .40], p = .043, n = 159. It is fragile: dropping either Kim or Wang makes it non-significant.
- **Non-BCI tasks.** Across the three non-BCI tasks (MATB, surgery, reaching) the pooled r is −.05 [−.27, .18].
- **All seven datasets.** The pooled r is +.10 [−.06, .26], p = .21, n = 242. This rules out the original r ≈ .5 across these paradigms. It cannot rule out a small effect of about .1–.25.

## Per-dataset results (primary pre-registered test)

| Dataset | Task / learning horizon | Session-1 EEG | n | r [95% CI] | Verdict | Report |
|---|---|---|---|---|---|---|
| Stieger 2021 | SMR-BCI cursor, 6–10 sessions over weeks | inter-trial (task) | 62 | +.04 [−.15, .23] | Not replicated | [REPORT](eeg_replication_stieger/REPORT.md) |
| Kim 2022 | SMR-BCI cursor, 2 sessions (24 runs) | eyes-open rest | 33 | +.17 [−.10, .43] | Not replicated (inter-trial alpha: +.34, p = .051) | [REPORT](eeg_replication_kim/REPORT.md) |
| Forenzo 2023 | MI/attention BCI, 5 days | 1 s pre-cue (task) | 25 | +.06 [−.29, .42] | Not replicated (little learning) | [REPORT](eeg_replication_forenzo/REPORT.md) |
| Wang 2026 | MI-BCI with adaptive decoders, 2 sessions of 1D | task trials (no inter-trial window released) | 39 | **+.47 [.21, .70]** | **Replicated** (caveats below) | [REPORT](eeg_replication_wang/REPORT.md) |
| COG-BCI (Hinss 2023) | NASA MATB-II multitask, 3 weekly sessions | eyes-closed rest | 29 | +.02 [−.34, .37] | Not replicated | [REPORT](eeg_replication_cogbci/REPORT.md) |
| Surgical (PhysioNet FLS) | laparoscopic skills, 5 attempts in one visit | first-attempt task | 20 | −.20 [−.63, .27] relative; +.07 absolute | Not replicated (weak test) | [REPORT](eeg_replication_surgical/REPORT.md) |
| Reaching (EEG-VML) | 3D reaching smoothness, one session | eyes-open rest | 34 | −.17 [−.44, .13] | Not replicated | [REPORT](eeg_replication_reaching/REPORT.md) |

Pooled He-lab analysis: [eeg_replication_helab_pooled/REPORT.md](eeg_replication_helab_pooled/REPORT.md).

## Exploratory all-dataset meta-analysis (`summary/all_meta.py`)
These are random-effects (DerSimonian–Laird) estimates on absolute frontal alpha.

| Predictor source | Pooled r [95% CI] | p | I² | Non-BCI only |
|---|---|---|---|---|
| Each dataset's primary source | +.10 [−.06, .26] | .21 | 33% | −.05 [−.27, .18] |
| Earliest task EEG in every dataset | +.13 [−.04, .30] | .14 | 40% | −.05 [−.27, .18] |

## Why the positive signals are not convincing
- **Wang 2026** (r = +.47):
  - The effect is not specific to frontal alpha. Beta, theta and broadband power predict too, and 55 of 62 channels are significant.
  - With broadband power in the model, alpha drops to p = .09.
  - Three of the four groups used decoders retrained each session, so people with large rhythms may simply be easier to decode.
  - The fixed-decoder (Stieger-like) subgroup gives r = .17 (n = 8).
  - In later 2D learning the sign reverses (r = −.33).
  - The release has data-integrity problems (mislabelled or duplicated screening runs).
- **Kim 2022** (inter-trial r = +.34):
  - Not the pre-registered primary.
  - Carried by the up–down task only.
  - Topography is suggestive of muscle or eye artifact at edge channels.
  - Disappears when single-session subjects are added.
- **Delta.** It shows positive hints in Kim, Forenzo and COG-BCI, but none survive correction, and Stieger's delta goes the other way.
- **Common pattern.** Where a positive association appears, it tracks short-horizon early BCI learning (1–2 sessions). It is absent over longer horizons (Stieger's weeks, Forenzo's 5 days) and in all non-BCI tasks.

## How these datasets differ from the 2012 study
- **Task.** None is a video game with hours of practice.
  - Four are motor-imagery BCIs, in which alpha/mu is itself the control signal.
  - MATB is the most Space-Fortress-like, but has only 3 points of about 15 minutes each.
  - Surgery and reaching are within-visit and saturate quickly.
- **Outcome reliability.** Learning slopes are modestly reliable at best (split-half .5–.8), and in Surgical it is about 0 across tasks. Slopes are dominated by starting performance (r ≈ −.4 to −.8 with baseline).
- **Power.** Each dataset alone (n = 20–62) is powered for r = .5 but not for r ≈ .3.

## Leads not yet tested
- **Chenot & Scannella (ISAE-SUPAERO; OSF fm58p).**
  - 165 participants with 64-channel rest EEG recorded in the same session as Space Fortress (single-task and multitask).
  - The Space Fortress scores are **not** in the public archive: we checked all 12,922 files.
  - With the scores, this would be the closest possible replication.
- **IEEE DataPort bimanual tracking.** Needs a paid DataPort subscription.
- **On request:**
  - Prat lab (language and Python learning, resting EEG);
  - Zeng (pilot training);
  - Shaw (alpha neurofeedback);
  - Ruggeri (6-week sequence learning).

## Process notes
- Subagents cannot write report files. Each team's `REPORT.md` was saved verbatim from its hand-back by the main session.
- The PI's "absolute, not baseline-corrected" addendum reached all teams before their primary analyses. Kim, Wang and the reaching team each disclose a debugging run or timing detail in their reports.
- One team's `pkill -f 01_extract.py` briefly killed three other teams' extractors. All of them verified their features were complete afterwards.
- Raw data were streamed and deleted. Extracted features are kept in each `feats/` folder (git-ignored).
- Python venv: `/private/tmp/claude-501/venv`. It is a temporary location, so recreate it inside `~/eegLearn` if it needs to last.
