# Fitbit Care Study: Aim 1 secondary analysis

Analysis code for an exploratory secondary analysis of the Fitbit Care Study
(NCT04712383), a 12-month randomized trial of a multimodal digital behavior
change intervention among 603 employees.

## Contents

- `aim1/01_*.R` to `aim1/16_*.R`: analysis scripts, run in numeric order
  (data management, frequentist MMRM and ordinal mixed models, Bayesian
  models with a community of priors, simulation, missing-data sensitivity,
  tables and figures, nonresponse analysis).
- `aim1/aim1_output/`: derived analysis data and model outputs.
- `aim1/Aim1_references.ris`: reference list (RIS format).
- `fitbit_eda.R`, `fitbit_eda_v2.R` and `eda_output/`, `eda_v2_output/`:
  exploratory data analysis and its outputs.

## Running

Set `data_dir` at the top of `aim1/01_data_management.R`,
`aim1/04_consistency_checks.R` and `aim1/10_intensity_skiplogic_check.R`
to the folder holding the trial data, then run the scripts from the `aim1/`
folder so that `aim1_output/` resolves.
