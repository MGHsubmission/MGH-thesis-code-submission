#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(cmdstanr)
  library(posterior)
  library(dplyr)
  library(tidyr)
  library(readr)
})

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0) y else x

parse_args <- function(x) {
  out <- list()
  for (arg in x) {
    if (!startsWith(arg, "--") || !grepl("=", arg, fixed = TRUE)) next
    bits <- strsplit(sub("^--", "", arg), "=", fixed = TRUE)[[1]]
    out[[bits[1]]] <- paste(bits[-1], collapse = "=")
  }
  out
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
script_dir <- dirname(normalizePath(script_file))
analysis_root <- normalizePath(
  args$analysis_root %||% file.path(script_dir, ".."),
  mustWork = TRUE
)
stan_file <- normalizePath(
  args$stan_file %||% file.path(script_dir, "absolute_change_state_space_zi_tobit.stan"),
  mustWork = TRUE
)
output_root <- normalizePath(
  args$output_root %||% file.path(analysis_root, "outputs", "supplementary_model"),
  mustWork = FALSE
)
genes <- strsplit(args$gene %||% "blaCTXM1,blaCTXM9", ",", fixed = TRUE)[[1]]
iter <- as.integer(args$iter %||% 1000L)
warmup <- as.integer(args$warmup %||% floor(iter / 2))
chains <- as.integer(args$chains %||% 2L)
parallel_chains <- as.integer(args$parallel_chains %||% chains)
seed <- as.integer(args$seed %||% 20260804L)
adapt_delta <- as.numeric(args$adapt_delta %||% 0.99)
max_treedepth <- as.integer(args$max_treedepth %||% 12L)
run_id <- args$run_id %||% format(Sys.time(), "%Y%m%d_%H%M%S")
lod_multiplier <- as.numeric(args$lod_multiplier %||% 1)
exclude_site <- args$exclude_site %||% ""
design_set <- args$design_set %||% "recommended_11"
prior_multiplier <- as.numeric(args$prior_multiplier %||% 1)
if (!is.finite(lod_multiplier) || lod_multiplier <= 0) {
  stop("lod_multiplier must be a positive finite number")
}
if (!is.finite(prior_multiplier) || prior_multiplier <= 0) {
  stop("prior_multiplier must be a positive finite number")
}

dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
mod <- cmdstan_model(stan_file)

make_previous_censored <- function(stan_data) {
  previous <- integer(stan_data$N_samples)
  previous[stan_data$sample_after] <- stan_data$abs_censored[stan_data$sample_before]
  previous
}

make_init <- function(data) {
  function(chain_id = 1) {
    z_init <- data$y_abs
    z_init[data$abs_censored == 1L] <- data$y_abs[data$abs_censored == 1L] - 0.25
    init <- list(
      beta_raw = rep(0, data$N_abx_groups),
      beta_global_abs = 0,
      tau_beta_abs = min(0.02, data$beta_prior_scale),
      alpha_abs = 0,
      sigma_process_abs = 0.2,
      sigma_swab_abs = 0.5,
      z_first_abs = z_init[data$patient_first_sample],
      eta_abs = rep(0, data$N_intervals),
      zi_intercept = qlogis(mean(data$abs_censored) / 2),
      zi_persistence = 0.5
    )
    if (grepl("mixture", basename(stan_file), fixed = TRUE)) {
      init$outlier_logit <- -2.94
      init$sigma_outlier_extra <- 0.8
    }
    init
  }
}

extract_ebfmi <- function(fit) {
  diag <- fit$diagnostic_summary()
  values <- if (is.data.frame(diag) && "ebfmi" %in% names(diag)) {
    diag$ebfmi
  } else if (is.list(diag) && "ebfmi" %in% names(diag)) {
    unlist(diag$ebfmi, use.names = FALSE)
  } else {
    NA_real_
  }
  if (any(is.finite(values))) min(values, na.rm = TRUE) else NA_real_
}

for (gene in genes) {
  message("Preparing ", gene)
  bundle_path <- file.path(
    analysis_root, "outputs", "stan_data_absolute_change",
    paste0(
      "stan_data_absolute_change_", gene,
      "_pooled_all_relative_16s_", design_set, ".rds"
    )
  )
  if (!file.exists(bundle_path)) {
    stop("Missing Stan data bundle: ", bundle_path, ". Run the preparation stages first.")
  }
  bundle <- readRDS(bundle_path)
  stan_data <- bundle$stan_data
  stan_data$alpha_prior_scale <- stan_data$alpha_prior_scale * prior_multiplier
  stan_data$beta_prior_scale <- stan_data$beta_prior_scale * prior_multiplier
  stan_data$sigma_process_prior_scale <- stan_data$sigma_process_prior_scale * prior_multiplier
  stan_data$sigma_swab_prior_scale <- stan_data$sigma_swab_prior_scale * prior_multiplier
  if (nzchar(exclude_site)) {
    sample_site <- sub("-.*$", "", bundle$samples$patient_id)
    keep_sample <- sample_site != exclude_site
    if (!any(keep_sample) || all(keep_sample)) {
      stop("exclude_site did not identify a proper subset: ", exclude_site)
    }
    sample_map <- integer(stan_data$N_samples)
    sample_map[keep_sample] <- seq_len(sum(keep_sample))
    keep_interval <- keep_sample[stan_data$sample_before] & keep_sample[stan_data$sample_after]
    retained_samples <- bundle$samples[keep_sample, , drop = FALSE]
    retained_patients <- unique(retained_samples$patient_id)

    stan_data$sample_before <- sample_map[stan_data$sample_before[keep_interval]]
    stan_data$sample_after <- sample_map[stan_data$sample_after[keep_interval]]
    stan_data$delta_t <- stan_data$delta_t[keep_interval]
    stan_data$abx_group_matrix <- stan_data$abx_group_matrix[keep_interval, , drop = FALSE]
    stan_data$y_abs <- stan_data$y_abs[keep_sample]
    stan_data$sigma_abs_obs <- stan_data$sigma_abs_obs[keep_sample]
    stan_data$abs_censored <- stan_data$abs_censored[keep_sample]
    stan_data$N_samples <- sum(keep_sample)
    stan_data$N_intervals <- sum(keep_interval)
    stan_data$N_patients <- length(retained_patients)
    stan_data$patient_first_sample <- vapply(
      retained_patients,
      function(id) which(retained_samples$patient_id == id)[1],
      integer(1)
    )
    bundle$samples <- retained_samples
  }
  # Threshold sensitivity keeps laboratory non-detects censored, changes their
  # censoring boundary, and additionally censors quantified values that fall
  # below a higher hypothetical threshold.  Lower thresholds cannot recover an
  # unobserved concentration and therefore never reclassify a non-detect.
  sensitivity_threshold <-
    log10(bundle$metadata$lod_value * lod_multiplier) - log10(bundle$samples$`16SrRNA`)
  originally_censored <- stan_data$abs_censored == 1L
  newly_censored <- !originally_censored & stan_data$y_abs <= sensitivity_threshold
  stan_data$abs_censored <- as.integer(originally_censored | newly_censored)
  stan_data$y_abs[stan_data$abs_censored == 1L] <-
    sensitivity_threshold[stan_data$abs_censored == 1L]
  stan_data$previous_censored <- make_previous_censored(stan_data)

  gene_dir <- file.path(output_root, run_id, gene)
  dir.create(gene_dir, recursive = TRUE, showWarnings = FALSE)
  stan_json <- file.path(gene_dir, "stan_data.json")
  write_stan_json(stan_data, stan_json)

  message("Sampling ", gene, " into ", gene_dir)
  fit <- mod$sample(
    data = stan_json,
    seed = seed,
    chains = chains,
    parallel_chains = parallel_chains,
    iter_warmup = warmup,
    iter_sampling = iter - warmup,
    adapt_delta = adapt_delta,
    max_treedepth = max_treedepth,
    init = make_init(stan_data),
    output_dir = gene_dir,
    refresh = max(1L, floor(iter / 10))
  )

  saveRDS(fit, file.path(gene_dir, "fit.rds"))
  saveRDS(
    list(
      gene = gene,
      bundle_path = bundle_path,
      run_id = run_id,
      iter = iter,
      warmup = warmup,
      chains = chains,
      parallel_chains = parallel_chains,
      seed = seed,
      adapt_delta = adapt_delta,
      max_treedepth = max_treedepth,
      lod_multiplier = lod_multiplier,
      excluded_site = exclude_site,
      design_set = design_set,
      prior_multiplier = prior_multiplier,
      original_censored = sum(originally_censored),
      newly_censored = sum(newly_censored),
      stan_file = stan_file,
      created_at = Sys.time()
    ),
    file.path(gene_dir, "metadata.rds")
  )

  sampler <- fit$sampler_diagnostics(format = "df")
  monitored <- c(
    "alpha_abs", "beta_abs", "beta_global_abs", "tau_beta_abs",
    "sigma_process_abs", "sigma_swab_abs", "zi_intercept", "zi_persistence",
    "outlier_logit", "outlier_probability", "sigma_outlier_extra"
  )
  available <- fit$metadata()$stan_variables
  parameter_summary <- fit$summary(variables = monitored[monitored %in% available])
  write_csv(parameter_summary, file.path(gene_dir, "parameter_summary.csv"))

  diagnostic_summary <- tibble(
    target_gene = gene,
    run_id = run_id,
    iter = iter,
    warmup = warmup,
    chains = chains,
    divergences = sum(sampler$divergent__),
    max_treedepth_hits = sum(sampler$treedepth__ >= max_treedepth),
    max_treedepth_observed = max(sampler$treedepth__),
    min_ebfmi = extract_ebfmi(fit),
    max_rhat = max(parameter_summary$rhat, na.rm = TRUE),
    min_ess_bulk = min(parameter_summary$ess_bulk, na.rm = TRUE),
    min_ess_tail = min(parameter_summary$ess_tail, na.rm = TRUE)
  )
  write_csv(diagnostic_summary, file.path(gene_dir, "diagnostic_summary.csv"))

  beta_draws <- fit$draws(variables = "beta_abs", format = "df") %>%
    as_tibble() %>%
    select(matches("^beta_abs\\[[0-9]+\\]$")) %>%
    pivot_longer(everything(), names_to = "variable", values_to = "beta") %>%
    mutate(
      group_index = as.integer(sub("^.*\\[([0-9]+)\\]$", "\\1", variable)),
      antibiotic_group = bundle$metadata$group_levels[group_index],
      percent_effect = (10^beta - 1) * 100
    ) %>%
    group_by(group_index, antibiotic_group) %>%
    summarise(
      target_gene = gene,
      mean = mean(percent_effect),
      median = median(percent_effect),
      q5 = quantile(percent_effect, 0.05),
      q95 = quantile(percent_effect, 0.95),
      p_negative = mean(percent_effect < 0),
      p_positive = mean(percent_effect > 0),
      .groups = "drop"
    )
  write_csv(beta_draws, file.path(gene_dir, "effect_summary.csv"))
  message("Completed ", gene)
}
