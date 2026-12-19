# Pre-registration (written before any data were obtained)
Primary test: rest-recording (pre-experiment, first rest file) log10 alpha (8-12 Hz) Welch power averaged over the
frontal channels available in the montage (AF3, AF4, FC3, FCz, FC4 per the sister paper, Phunruangsakao 2025;
README lists FCz/FC3/FC4 as primary) vs learning, where learning = post minus pre tracking performance
(per-subject means of 4 pre and 4 post trials) residualised on pre performance, with stimulation group as covariate.
Two-sided, alpha=.05. Everything else (delta, all-channel FDR maps, within-train slope, pre-session EEG,
no-stimulation-only subgroup n=20) is exploratory. Caveat: shared .fif files are CSD-rereferenced and
baseline-corrected to pre-rest; raw .pickle files should be used for spectra if they are not.
