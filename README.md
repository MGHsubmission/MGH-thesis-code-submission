# MGH thesis runnable code package

Candidate number: 1101786  

Thesis title: Quantifying the longitudinal associations of different antibiotic treatments and carriage dynamic of extended-spectrum beta-lactamase (ESBL) genes in adults with ventilator-associated pneumonia

MSc Modelling for Global Health, University of Oxford, 2025-26

This is a demonstration of the data preparation and model fitting code
for the thesis can run from a self-contained project. It is not intended to
reproduce the exact numerical estimates in the submitted thesis because the
original research dataset is confidential and is not distributed here.

## Data notice

`data/demo.RData` is a synthetic demonstration input. It preserves the
object and variable structure required by the analysis code but is not a
screened copy or subset of the confidential research dataset. Results
obtained from this file have no scientific interpretation and must not be
compared with the thesis estimates.

The runner requires these R objects in the data file:

- `long_abxgene`
- `sw_df`
- `b1set`
- `b2`

`data/antibiotic_grouping.csv` supplies the antibiotic-to-model-group mapping.

## Scope

The package contains only the code required to:

1. construct the longitudinal sample and interval data;
2. estimate the qPCR measurement-error spline;
3. construct antibiotic group-day exposure matrices;
4. construct Stan inputs for both target genes;
5. fit the primary censoring-only model; and
6. fit the supplementary excess non-quantification model.

## Software

- R 4.5.1
- CmdStanR 0.9.0.9000
- CmdStan 2.38.0
- posterior 1.6.1
- Primary-model seed: 20260721
- Supplementary-model seed: 20260804

The package versions present when this folder was assembled are listed in
`software_versions.csv`.

## Running the package

Run all commands from this folder.

Install the required R packages and, if necessary, CmdStan:

```sh
Rscript install_dependencies.R --install_cmdstan=true
```

Check software, input objects, required files, and R syntax without creating
analysis outputs:

```sh
Rscript run_analysis.R --mode=preflight
```

Rebuild all model inputs without fitting:

```sh
Rscript run_analysis.R --mode=prepare
```

Compile both Stan models and run short connectivity checks:

```sh
Rscript run_analysis.R --mode=smoke --run_id_suffix=currentdate_check
```

Smoke runs use two chains with 100 total iterations per chain, including 50
warm-up iterations. They prove code and data connectivity only and must not be
used for inference or convergence assessment. Sampler warnings are expected
with such short chains and synthetic data; they do not invalidate the software
executability check.

Run the full fitting pipeline:

```sh
Rscript run_analysis.R --mode=full --run_id_suffix=currentdate_full
```

Full runs use four chains and 30,000 total iterations per chain, including
10,000 warm-up and 20,000 retained iterations. They can take many hours.

## Outputs

Generated files are written under `outputs/`:

- `prepared_data/`
- `qpcr_sigma_spline/`
- `antibiotic_group_matrix/`
- `stan_data_absolute_change/`
- `model_fits_absolute_change/<run_id>/`
- `supplementary_model/<run_id>/`

The `outputs/` directory is excluded from version control except for its
placeholder. Numerical output from the synthetic demonstration data is not part
of the committee submission.
