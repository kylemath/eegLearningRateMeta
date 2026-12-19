# Datasets for testing "session-1 EEG alpha predicts learning slope"

Compiled 2026-10-07 from four searches: OpenNeuro/NEMAR catalogue, literature-first, BCI/motor-learning collections, and general repository APIs (Zenodo, figshare, OSF, Dryad, Dataverse, Mendeley).

**Criteria**
- Any EEG from session 1 counts; a dedicated rest recording is not required.
- There must be a performance measure repeated over time, so each person gets a learning slope.
- The task should be hard enough for people to differ in how fast they learn.
- Target n ≥ 20.
- The data must be openly downloadable.

"Verified" means a search agent opened the repository record or file listing. Nothing has been downloaded yet.

**Already done**
- **Stieger 2021:** tested, NOT replicated (r = .04, n = 62). See `eeg_replication_stieger/`.
- **Bimanual tracking (IEEE DataPort):** blocked; needs a paid subscription. See `eeg_replication_bimanual/`.

## Tier 1: open, multi-day, behaviour in files (verified)

| # | Dataset | n | Learning measure / timespan | Session-1 EEG | Size | Notes |
|---|---|---|---|---|---|---|
| 1 | **Kim et al. 2022**, meditation + SMR-BCI (He lab). figshare [21644429](https://doi.org/10.6084/m9.figshare.21644429) | 37 naive | Per-trial hit/miss over 2 days × 12 runs | 5 min rest before any BCI, plus task EEG; 62 ch, 1000 Hz | 56 GB | Same pipeline and format as Stieger, so our code mostly reuses. A ~20 min meditation/control intervention sits mid-session. |
| 2 | **NETBCI** (Corsi, De Vico Fallani). [doi:10.57745/RBJRC7](https://doi.org/10.57745/RBJRC7) | 19 | Online hit-% per run over 4 days × 6 runs, already in participants.tsv | 2 × 3 min eyes-open rest, plus task EEG; 74 ch EEG + MEG | 49 GB | Small n. Authors already published "connectivity predicts BCI performance" (NeuroImage 2020). MOABB loader `NETBCI2026`. |
| 3 | **COG-BCI** (Hinss et al. 2023). Zenodo [7413650](https://zenodo.org/records/7413650) | 29 | MATB-II multitask (easy/medium/hard) over 3 sessions a week apart | 1 min eyes-open + 1 min eyes-closed rest, plus task; 64 ch, 500 Hz | 32 GB | **Most Space-Fortress-like task.** Only 3 time points of about 15 min each, so the MATB score has to be built from the logs. |
| 4 | **Forenzo et al. 2023**, MI + overt spatial attention (He lab). KiltHub [23677098](https://doi.org/10.1184/R1/23677098) | 25 | Per-trial outcome over 5 sessions (81 runs) | Task only; 64 ch, 1000 Hz | 94 GB | Prior BCI experience varied. Conditions change across days, so slopes are computed within each paradigm. |
| 5 | **Wang & He 2026**, joint-learning MI-BCI. KiltHub [32293995](https://doi.org/10.1184/R1/32293995) | 31 (39 folders) | Per-trial hit/miss over 4–8 sessions | run0 screening, plus trial-segmented EEG; 62 ch | 64 GB | Naive participants. 4 groups with different decoders/feedback. CC BY-NC. |
| 6 | **Kumar et al. 2024** (Millán lab). Zenodo [10694880](https://zenodo.org/records/10694880) | 18 naive | Online hit/timeout over 1 offline + 5 online days | Day-1 offline MI task; 22 ch, 512 Hz | 4.5 GB | Cheapest to test. Two decoder protocols. MOABB `Kumar2024`. |
| 7 | **Alawieh et al. 2025**, MI-BCI + spinal stimulation. Zenodo [15454355](https://zenodo.org/records/15454355) | ~16 usable | Hits per run over ~5 days | Day-1 offline calibration; 32 ch | 18 GB | Stimulation is a confound. One search found online files for only 1 of the 10 stimulated subjects. |

**He-lab pooling option.** Kim 2022, Forenzo 2023 and Wang 2026 are independent samples recorded with the same BCI2000 cursor setup as Stieger. Pooled, that is roughly 90 more people with multi-session slopes, and it can reuse `eeg_replication_stieger/code`.

## Tier 2: open, strong session-1 EEG, but learning is within one visit

| Dataset | n | Learning measure | Session-1 EEG | Size | Notes |
|---|---|---|---|---|---|
| **PhysioNet FLS surgical training**, [eeg-eye-gaze-for-fls-tasks](https://physionet.org/content/eeg-eye-gaze-for-fls-tasks/1.0.0/) | 25 | Scored attempts (up to 5) at peg transfer / pattern cut / suturing (PerformanceScores.csv) | First-attempt task EEG; 128 ch | 2.7 GB zipped | A real hard skill. Experience ranges from 0 to >1000 h, so it needs a covariate. The authors already modelled first-attempt EEG → learning rate (Surg Endosc 2023). A sibling da Vinci set (33 GB) has short slopes. |
| **EEG-VML** (Özdenizci). Zenodo [1434949](https://zenodo.org/records/1434949) | 34 | 250 scored 3D reaches; smoothness recomputed from trajectories | 5 min eyes-open rest before the task; 120 ch | 18 GB | Cleanest "rest before → learning" design. Weight added in blocks 3–4. Learning saturates in about 100 trials. |
| **Dreyer et al. 2023**. Zenodo [8089820](https://zenodo.org/records/8089820) | 87 | Online accuracy over 4 runs | 3 min eyes-open + 3 min eyes-closed baseline | 27.5 GB | Largest n, but only 4 points. |
| **ds006502** (Bönstrup/Cohen), **MEG** | 31 | Finger-sequence tapping, 36 trials, plus retests at 24 h and 30 d | 6 min rest before | 103 GB | Ideal design, but MEG. |

## Highest-value leads that are NOT public (email the authors)

- **Hamann, Schön & Carstengerdes 2026** (DLR; Front. Neuroergonomics 7:1894934, doi 10.3389/fnrgo.2026.1894934): Space Fortress (CogWorks Python version).
  - n = 26, six 2-min games in one session, plus a dual n-back task in balanced order.
  - EEG: LiveAmp 26 channels, FCz online reference; no TP9/TP10, FT9/FT10, T7 or T8.
  - Data "will be made available by the authors, without undue reservation". Contact anneke.hamann@dlr.de.
  - They predicted score LEVEL, not learning rate. Learning is within-session (score −161 → 71 over 6 games).

- **Chenot & Scannella (ISAE-SUPAERO)**, OSF [fm58p](https://osf.io/fm58p): "EEG microstates, Executive Functions, Space Fortress".
  - 165 people with 64-channel BioSemi rest EEG are public.
  - **The Space Fortress scores are not shared**, and a linked project (5t3re) is private.
  - With the scores, this would be a direct Space Fortress replication at n = 165.
- **Prat et al.** (U Washington):
  - 2016: resting EEG predicted French learning over 8 weeks.
  - 2020: rest EEG predicted Python learning over 10 sessions, n = 36. Only derived band powers are on GitHub (no alpha, no raw EEG).
- **Zhao/Zeng 2024** (Concordia): flight-simulator pilot training, 22 sessions, 64 ch with rest.
- **Su, Hsueh, Chen & Shaw 2021** (Fu-Zen Shaw, NCU Taiwan): resting alpha predicted alpha-neurofeedback learning, 12 sessions, n = 46.
- **Ruggeri et al. 2023**: 30 home sessions over 6 weeks of sequence learning with 4 hd-EEG lab sessions, n = 30. Only phase-locking values are public; raw EEG is on request.
- **Others on request:**
  - Li et al. 2021: SMR neurofeedback, n = 27.
  - Dyck & Klaes 2024: multi-day sequence learning, n = 25.
  - Omurtag 2025: laparoscopic learning, n = 31; its Zenodo DOI returns 404.

## Rejected (main reasons)

- **Iwama BMI-HDEEG** (ds004444–8): the learning measure is ERD from the EEG itself, which is circular with an alpha predictor.
- **WBCIC-SHU, Ma 2020/2022, OpenBMI, Zhou 7-day MI**: no feedback, so no online learning measure.
- **PEERS, HBN seqLearning, ds004166 WM training**: practice or transfer measures rather than skill learning.
- **Edelman 2019**: the training sessions are not shared.
- **Single session or small n**: Cavanagh 8-bit game (n = 17), MOBA ds005520, Steer-the-Ship (n = 21), Drum Trainer.
- **No EEG or no scores**: CogWorks Space Fortress (OSF v5mzx; behaviour only, n = 9), Zenodo driving-simulator skill database (no scores).
