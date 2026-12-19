This README.txt file was generated on 20260515 by Hanwen Wang

#
# General instructions for completing README:
# For sections that are non-applicable, mark as N/A (do not delete any sections).
# Please leave all commented sections in README (do not delete any text).
#

-------------------
GENERAL INFORMATION
-------------------

1. Title of Dataset:
EEG Dataset for Sensory-Guided Joint Learning in Motor Imagery Brain-Computer Interfaces


#
# Authors: Include contact information for at least the
# first author and corresponding author (if not the same),
# specifically email address, phone number (optional, but preferred), and institution.
# Contact information for all authors is preferred.
#

2. Author Information
<create a new entry for each additional author>

First Author Contact Information
    Name: Hanwen Wang
    ORCiD: 0000-0001-5852-3275
    Institution: Department of Biomedical Engineering, Carnegie Mellon University

Corresponding Author Contact Information
    Name: Bin He
    ORCiD: 0000-0003-2944-8602
    Institution: Department of Biomedical Engineering, Carnegie Mellon University
    Email: bhe1@andrew.cmu.edu

---------------------
DATA & FILE OVERVIEW
---------------------

#
# Directory of Files in Dataset: List and define the different
# files included in the dataset. This serves as its table of
# contents.
#

Directory of Files:

   A. Folder: BCI2000Control/
      Short description:
      De-identified run-level EEG data from the BCI2000 control group. This group contains early
      BCI2000 cursor-control runs and later EEGNet-based long-term runs.

   B. Folder: JointLearning/
      Short description:
      De-identified run-level EEG data from the sensory-guided joint learning group.

   C. Folder: TactileControl/
      Short description:
      De-identified run-level EEG data from the tactile stimulation control group.

   D. Folder: EEGNetControl/
      Short description:
      De-identified run-level EEG data from the EEGNet control group.

   E. Filename pattern:
      GroupName/SXXX/SXXX_run0.mat
      GroupName/SXXX/SXXX_sessYY_runZZ.mat
      GroupName/SXXX/SXXX_sessYY_runZZUD.mat


Additional Notes on File Relationships, Context, or Content
(for example, if a user wants to reuse and/or cite your data,
what information would you want them to know?):

This dataset contains de-identified EEG data from motor imagery brain-computer interface experiments.
The data are organized by experimental group, anonymous subject ID, session, and run. Each run-level
.mat file contains a single MATLAB structure named runData.

The released EEG signals are segmented into trial-level data. No additional filtering or downsampling
has been applied to the released EEG signals.

The dataset includes two storage formats:

1. Fixed-length EEGNet-style runs:
   trialSignal is stored as a numeric 3D array:
       samples x channels x trials

2. Variable-length BCI2000-style cursor-control runs:
   trialSignal is stored as a cell array:
       one cell per trial, each cell containing trialLength x channels

For feedback runs, trial-level online accuracy and trial-level behavioral outcomes are provided
when available. 

#
# File Naming Convention: Define your File Naming Convention
# (FNC), the framework used for naming your files systematically
# to describe what they contain, which could be combined with the
# Directory of Files.
#

File Naming Convention:

- Main folders are named by experimental group:
    BCI2000Control
    JointLearning
    TactileControl
    EEGNetControl

- Subject folders are named as SXXX, where XXX is an anonymous subject ID.

- Each .mat file corresponds to one experimental run.

- Initial BCI2000 screening runs are named:
    SXXX_run0.mat

  Example:
    S001_run0.mat

- Standard session/run files are named:
    SXXX_sessYY_runZZ.mat

  where:
    SXXX   = anonymous subject ID
    sessYY = session index
    runZZ  = run index within that session

  Examples:
    S001_sess01_run01.mat
    S001_sess01_run02.mat
    S001_sess04_run06.mat

- For BCI2000Control up/down runs, the suffix UD is added:
    SXXX_sessYY_runZZUD.mat

  Example:
    S001_sess03_run01UD.mat


#
# Data Description: A data description, dictionary, or codebook
# defines the variables and abbreviations used in a dataset. This
# information can be included in the README file, in a separate
# file, or as part of the data file. If it is in a separate file
# or in the data file, explain where this information is located
# and ensure that it is accessible without specialized software.
# (We recommend using plain text files or tabular plain text CSV
# files exported from spreadsheet software.)
#

-----------------------------------------
DATA DESCRIPTION FOR: SXXX_run0.mat / SXXX_sessYY_runZZ.mat / SXXX_sessYY_runZZUD.mat
-----------------------------------------

1. Number of variables:
Each .mat file contains one main MATLAB structure:

    runData


2. Number of cases/rows:
Varies by run.

For fixed-length EEGNet-style runs, trial data are generally organised as:

    samples x channels x trials

For variable-length BCI2000-style runs, trial data are stored as a cell array with one cell per trial.


3. Missing data codes:

        NaN        Missing or non-applicable numeric value
        N/A        Non-applicable field

Notes:
- Behavioral information is not available for no-feedback runs.
- Session-initial no-feedback runs contain trialSignal and target labels, but do not contain
  trialMoveRight, trialFeedbackLabel, trial-level online_acc, or trial-level behavioural outcomes.
- Trial-level behavioral outcomes, including hit, miss, abort, forcehit, and forcemiss, are
  retained in trialInfo when available.



4. Variable List

    A. Name: runData
       Description:
       MATLAB structure containing trial-level EEG data, target labels, trial-level information,
       trial-level behavioural outcomes when available, and minimal metadata.

       Main fields:

       runData.trialSignal
           Description:
           Segmented EEG signal for each trial.

           Format 1: numeric array for fixed-length EEGNet-style runs:
               samples x selected_channels x trials

           Typical size:
               5000 x nChannels x nTrials

           Format 2: cell array for variable-length BCI2000-style runs:
               each cell contains trialLength x selected_channels

           Data type:
               double

       runData.trialTargetClass
           Description:
           Target class over time within each trial for EEGNet-style runs.

           Format:
               samples x trials

           Present in:
               JointLearning
               TactileControl
               EEGNetControl
               EEGNet-based BCI2000Control long-term runs

       runData.trialTargetCode
           Description:
           Target code over time within each trial for BCI2000-style runs.

           Format:
               cell array, one cell per trial

           Present in:
               BCI2000Control BCI2000-style cursor-control runs

       runData.trialMoveRight
           Description:
           Online classifier or movement-direction output over time.

           Format:
               samples x trials

           Present only for EEGNet-style feedback runs.
           Not present for no-feedback runs.

       runData.trialFeedbackLabel
           Description:
           Feedback label over time.

           Format:
               samples x trials

           Present only for EEGNet-style feedback runs.
           Not present for no-feedback runs.

       runData.trialCursorPosX
           Description:
           Cursor X-position trajectory for each trial.

           Format:
               cell array, one cell per trial

           Present in:
               BCI2000Control BCI2000-style left/right and 2D cursor-control runs.

       runData.trialCursorPosY
           Description:
           Cursor Y-position trajectory for each trial.

           Format:
               cell array, one cell per trial

           Present in:
               BCI2000Control BCI2000-style up/down and 2D cursor-control runs.

           Notes:
               Cursor positions are retained for BCI2000-style control runs from run0 to run36.

       runData.trialInfo
           Description:
           MATLAB table containing trial-level information.

           Field descriptions:
               subject_id:
                   Anonymous subject ID.

               run_label:
                   Run label used in the public release, such as run0, sess01_run01,
                   or sess03_run01UD.

               raw_run_name:
                   Original run identifier, such as R1, R13UD, or R37. 

               session_index:
                   Session index.

               run_index:
                   Run index within the session.

               original_run:
                   Original run number when applicable.

               trial_index:
                   Trial index within the run.

               trial_start_sample:
                   Trial start sample in the original run recording.

               trial_end_sample:
                   Trial end sample in the original run recording.

               trial_length_samples:
                   Number of samples in the trial.

               trial_start_time_sec:
                   Trial start time in seconds.

               trial_end_time_sec:
                   Trial end time in seconds.

               target_label:
                   Target label for the trial.

               online_acc:
                   Trial-level online classifier-direction accuracy for feedback runs.
                   This field is absent for no-feedback runs.

               hit:
                   Trial-level indicator for trials reaching the correct target boundary.

               miss:
                   Trial-level indicator for trials reaching an incorrect target boundary.

               abort:
                   Trial-level indicator for trials not reaching a target boundary within the trial.

               forcehit:
                   Trial-level indicator for abort trials whose final direction or final cursor
                   position was closest to the correct target.

               forcemiss:
                   Trial-level indicator for abort trials whose final direction or final cursor
                   position was not closest to the correct target.

               outcome:
                   Categorical trial-level behavioural outcome, such as hit, miss, or abort.

               force_label:
                   Categorical forced-label outcome for abort trials, such as forcehit or forcemiss.

           Notes:
               Trial-level behavioral outcome fields are present only when available and applicable.
               They are not included for no-feedback runs.

       runData.meta
           Description:
           Metadata structure.

           Retained fields:
               group
               subject_id
               run
               sampling_rate_hz
               task_type
               signal_format
               selected_channels
               n_trials

           Field descriptions:
               group:
                   Experimental group name.

               subject_id:
                   Anonymous subject ID.

               run:
                   Run label, such as run0, sess01_run01, or sess03_run01UD.

               sampling_rate_hz:
                   Sampling rate of the EEG recording.

               task_type:
                   Task or run type, such as BCI2000 left/right control, BCI2000 up/down control,
                   1D EEGNet-style control, or 2D EEGNet-style control.

               signal_format:
                   Description of how trialSignal is stored.

               selected_channels:
                   EEG channels included in the released data.

               n_trials:
                   Number of valid segmented trials in the run.


5. Target labels and behavioral outcomes

Target labels differ across task types.

For EEGNet-style 1D and 2D runs:
    The target labels are stored in runData.trialTargetClass and summarized in
    runData.trialInfo.target_label. 0: left, 1: right, 2: up, 3: down.

For BCI2000-style runs:
    Target labels are stored in runData.trialTargetCode and summarized in
    runData.trialInfo.target_label.
    left/right runs: 1: right, 2: left;
    up/down runs: 1: up, 2: down;
    2D runs: 1: right, 2: left, 3: up, 4 down.

Task types are indicated in:

    runData.meta.task_type


Behavioral outcome labels are included in trialInfo when available:

    hit:
        Trial reached the correct target boundary.

    miss:
        Trial reached an incorrect target boundary.

    abort:
        Trial did not reach a target boundary within the trial.

    forcehit:
        Abort trial whose final direction or final cursor position was closest to the correct target.

    forcemiss:
        Abort trial whose final direction or final cursor position was not closest to the correct target.


--------------------------
EXPERIMENTAL DESIGN
--------------------------

Study Overview:

This dataset was collected from a motor imagery brain-computer interface study evaluating a
sensory-guided human-machine joint learning framework. Participants performed motor imagery BCI
tasks across multiple sessions and runs. The released data include segmented EEG recordings,
target labels, online classifier outputs for feedback runs, trial-level online accuracy for feedback
runs, and trial-level behavioral outcomes when available.

The study includes four experimental groups:

1. JointLearning
   Participants received sensory-guided joint learning training, combining tactile sensory guidance
   with adaptive machine learning.

2. TactileControl
   Participants received tactile stimulation control training without the full joint learning
   framework.

3. EEGNetControl
   Participants performed online training with the feedbacks from EEGNet.

4. BCI2000Control
   Participants performed BCI2000-based control runs and, for a subset of subjects.


Please refer to the associated manuscript for complete details regarding participant recruitment,
group assignment, task design, training protocol, and statistical analysis.

--------------------------
CITATION
--------------------------

If using this dataset, please cite the associated manuscript:

N/A