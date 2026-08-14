# Runnable-package manifest

This manifest records the files required to demonstrate preparation and model
fitting with the synthetic demonstration dataset.

## Root entry points

- `run_analysis.R` - preflight, preparation, smoke-fit, and full-fit orchestration.
- `install_dependencies.R` - installation of required R packages and optional
  installation of CmdStan 2.38.0.
- `software_versions.csv` - software versions used when the package was assembled.
- `runable.Rproj` - RStudio project file; command-line execution does
  not depend on it.

## Inputs

- `data/demo.RData` - synthetic demonstration data with the required R
  object and variable structure; it is not a copy or subset of the confidential
  research observations.
- `data/antibiotic_grouping.csv` - antibiotic-name and model-group mapping.

## Code files

- `code/00_common.R` - portable paths, package imports, constants, data loading,
  argument parsing, and shared validation helpers.
- `code/01_prepare_absolute_data.R` - sample, patient, censoring, and interval
  preparation.
- `code/02_make_qpcr_sigma_spline.R` - qPCR technical-error estimation from
  replicate measurements.
- `code/03_make_antibiotic_group_matrix.R` - interval-level antibiotic group-day
  exposure construction.
- `code/04_make_stan_data_absolute_change.R` - gene-specific Stan input bundles
  for the 16S-normalised outcome.
- `code/05_fit_absolute_change_model.R` - primary censoring-only model fitting
  and basic fit summaries.
- `code/11_fit_detection_mixture_model.R` - supplementary excess
  non-quantification model fitting and basic fit summaries.
- `code/absolute_change_state_space_hier_compact.stan` - primary Stan model.
- `code/absolute_change_state_space_zi_tobit.stan` - supplementary Stan model.

## Generated output locations

- `outputs/prepared_data/`
- `outputs/qpcr_sigma_spline/`
- `outputs/antibiotic_group_matrix/`
- `outputs/stan_data_absolute_change/`
- `outputs/model_fits_absolute_change/`
- `outputs/supplementary_model/`
