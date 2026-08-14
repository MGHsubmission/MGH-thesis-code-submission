#!/usr/bin/env Rscript

# Minimal standalone entry point for the committee code package.
# It prepares model inputs and fits the primary censoring-only and supplementary
# excess non-quantification models. It deliberately does not recreate thesis
# plots, posterior predictive figures, model-comparison plots, or sensitivities.

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L) y else x

parse_args <- function(x) {
  out <- list()
  for (arg in x) {
    if (!startsWith(arg, "--") || !grepl("=", arg, fixed = TRUE)) next
    bits <- strsplit(sub("^--", "", arg), "=", fixed = TRUE)[[1]]
    out[[bits[1]]] <- paste(bits[-1], collapse = "=")
  }
  out
}

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- dirname(normalizePath(script_file))
setwd(root)

args <- parse_args(commandArgs(trailingOnly = TRUE))
mode <- tolower(args$mode %||% "preflight")
if (!mode %in% c("preflight", "prepare", "smoke", "full")) {
  stop("mode must be one of: preflight, prepare, smoke, full")
}
run_suffix <- args$run_id_suffix %||% format(Sys.time(), "%Y%m%d_%H%M%S")

required_packages <- c(
  "cmdstanr", "posterior", "dplyr", "tidyr", "readr", "tibble",
  "purrr", "stringr"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop(
    "Missing R packages: ", paste(missing_packages, collapse = ", "),
    ". Run `Rscript install_dependencies.R` first."
  )
}

required_inputs <- c(
  "data/demo.RData",
  "data/antibiotic_grouping.csv",
  "code/00_common.R",
  "code/01_prepare_absolute_data.R",
  "code/02_make_qpcr_sigma_spline.R",
  "code/03_make_antibiotic_group_matrix.R",
  "code/04_make_stan_data_absolute_change.R",
  "code/05_fit_absolute_change_model.R",
  "code/11_fit_detection_mixture_model.R",
  "code/absolute_change_state_space_hier_compact.stan",
  "code/absolute_change_state_space_zi_tobit.stan"
)
missing_inputs <- required_inputs[!file.exists(required_inputs)]
if (length(missing_inputs)) {
  stop("Missing required files: ", paste(missing_inputs, collapse = ", "))
}

source_env <- new.env(parent = emptyenv())
load("data/demo.RData", envir = source_env)
required_objects <- c("long_abxgene", "sw_df", "b1set", "b2")
missing_objects <- setdiff(required_objects, ls(source_env))
if (length(missing_objects)) {
  stop("Input RData is missing objects: ", paste(missing_objects, collapse = ", "))
}

r_scripts <- sort(list.files("code", pattern = "[.]R$", full.names = TRUE))
invisible(lapply(r_scripts, parse))

cmdstan_version <- tryCatch(
  as.character(cmdstanr::cmdstan_version()),
  error = function(e) NA_character_
)
if (is.na(cmdstan_version)) {
  stop(
    "CmdStan is not configured. Run `Rscript install_dependencies.R --install_cmdstan=true` ",
    "or configure an existing CmdStan installation."
  )
}

message("Preflight passed")
message("  R: ", as.character(getRversion()))
message("  CmdStanR: ", as.character(utils::packageVersion("cmdstanr")))
message("  CmdStan: ", cmdstan_version)
message("  Synthetic demo-data objects: ", paste(required_objects, collapse = ", "))
if (mode == "preflight") quit(save = "no", status = 0L)

rscript <- file.path(R.home("bin"), "Rscript")
run_r <- function(script, script_args = character()) {
  command_args <- c(file.path("code", script), script_args)
  message("\n>>> ", paste(c("Rscript", command_args), collapse = " "))
  status <- system2(rscript, shQuote(command_args))
  if (!identical(status, 0L)) {
    stop("Stage failed with status ", status, ": ", script)
  }
}

# Required preparation chain. Audit outputs are disabled because the committee
# package is designed for synthetic data and model executability, not row-level
# replication of the confidential analysis dataset.
run_r("01_prepare_absolute_data.R", "--write_audit=false")
run_r("02_make_qpcr_sigma_spline.R", "--write_audit=false")
run_r("03_make_antibiotic_group_matrix.R", "--write_audit=false")
run_r(
  "04_make_stan_data_absolute_change.R",
  c(
    "--gene=all", "--sigma_source=pooled", "--start_rule=all",
    "--outcome_scale=relative_16s", "--design_set=recommended_11"
  )
)
if (mode == "prepare") {
  message("\nPreparation completed successfully; no models were fitted.")
  quit(save = "no", status = 0L)
}

if (identical(mode, "full")) {
  total_iter <- 30000L
  warmup <- 10000L
  chains <- 4L
} else {
  # Compilation/connectivity check only; not suitable for inference.
  total_iter <- 100L
  warmup <- 50L
  chains <- 2L
}

primary_id <- paste0("primary_recommended11_", mode, "_", run_suffix)
run_r(
  "05_fit_absolute_change_model.R",
  c(
    "--gene=all", "--sigma_source=pooled", "--start_rule=all",
    "--outcome_scale=relative_16s", "--design_set=recommended_11",
    "--stan_file=absolute_change_state_space_hier_compact.stan",
    paste0("--iter=", total_iter), paste0("--warmup=", warmup),
    paste0("--chains=", chains), "--adapt_delta=0.99",
    "--max_treedepth=12", "--seed=20260721",
    paste0("--run_id=", primary_id)
  )
)

supplementary_id <- paste0("supplementary_", mode, "_", run_suffix)
fit_supplementary <- function(gene, adapt_delta) {
  run_r(
    "11_fit_detection_mixture_model.R",
    c(
      "--analysis_root=.", "--output_root=outputs/supplementary_model",
      paste0("--gene=", gene), paste0("--iter=", total_iter),
      paste0("--warmup=", warmup), paste0("--chains=", chains),
      paste0("--parallel_chains=", min(chains, 2L)),
      paste0("--adapt_delta=", adapt_delta), "--max_treedepth=13",
      "--seed=20260804", paste0("--run_id=", supplementary_id)
    )
  )
}

if (identical(mode, "full")) {
  fit_supplementary("blaCTXM1", 0.99)
  fit_supplementary("blaCTXM9", 0.975)
} else {
  fit_supplementary("blaCTXM1,blaCTXM9", 0.99)
}

message("\nMinimal fitting pipeline completed successfully.")
message("Primary run: outputs/model_fits_absolute_change/", primary_id)
message("Supplementary run: outputs/supplementary_model/", supplementary_id)
