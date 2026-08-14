script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file)), "00_common.R"))
suppressPackageStartupMessages({
  library(cmdstanr)
})

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

args <- parse_cli_args(list(
  gene = "blaCTXM1",
  sigma_source = "pooled",
  start_rule = "all",
  outcome_scale = "absolute",
  design_set = "recommended_11",
  stan_file = "absolute_change_state_space_compact.stan",
  iter = "20000",
  warmup = "10000",
  chains = "4",
  seed = "20260721",
  adapt_delta = "0.95",
  max_treedepth = "10",
  run_id = format(Sys.time(), "%Y%m%d_%H%M%S")
))

genes <- if (args$gene == "all") target_genes else strsplit(args$gene, ",", fixed = TRUE)[[1]]
sigma_source <- args$sigma_source
start_rule <- args$start_rule
if (!start_rule %in% c("all", "first_detected")) {
  stop("Unsupported start_rule: ", start_rule, ". Use 'all' or 'first_detected'.")
}
outcome_scale <- args$outcome_scale
design_set <- args$design_set
iter <- as_int_arg(args$iter, 20000L)
warmup <- as_int_arg(args$warmup, 10000L)
if (is.na(iter) || iter <= 0L) {
  stop("iter must be a positive integer (total iterations per chain).")
}
if (is.na(warmup) || warmup < 0L || warmup >= iter) {
  stop("warmup must be non-negative and smaller than iter.")
}
iter_sampling <- iter - warmup
chains <- as_int_arg(args$chains, 4L)
seed <- as_int_arg(args$seed, 20260721L)
adapt_delta <- as_num_arg(args$adapt_delta, 0.95)
max_treedepth <- as_int_arg(args$max_treedepth, 10L)
run_id <- args$run_id

stan_file <- if (grepl("^/", args$stan_file)) args$stan_file else file.path(code_dir, args$stan_file)
if (!file.exists(stan_file)) stop("Missing Stan model file: ", stan_file)

parse_index <- function(variable) {
  as.integer(sub("^.*\\[([0-9]+)\\]$", "\\1", variable))
}

summarise_beta_effects <- function(fit, metadata, fit_dir) {
  beta_summary <- fit$summary(variables = "beta_abs") %>%
    mutate(
      group_index = parse_index(variable),
      antibiotic_group = metadata$group_levels[group_index]
    ) %>%
    transmute(
      beta_variable = variable,
      group_index,
      antibiotic_group,
      rhat,
      ess_bulk,
      ess_tail
    )

  beta_draws <- fit$draws(variables = "beta_abs", format = "df") %>%
    as_tibble() %>%
    select(matches("^beta_abs\\[[0-9]+\\]$")) %>%
    pivot_longer(everything(), names_to = "beta_variable", values_to = "beta_abs") %>%
    mutate(
      group_index = parse_index(beta_variable),
      antibiotic_group = metadata$group_levels[group_index],
      fold_effect_abs = 10^beta_abs,
      percent_effect_abs = (fold_effect_abs - 1) * 100
    )

  beta_effect <- beta_draws %>%
    group_by(group_index, antibiotic_group) %>%
    summarise(
      target_gene = metadata$target_gene,
      sigma_source_requested = metadata$sigma_source_requested,
      sigma_source_used = metadata$sigma_source_used,
      start_rule = metadata$start_rule,
      outcome_scale = metadata$outcome_scale %||% "absolute",
      design_set = metadata$design_set %||% "recommended_11",
      response = metadata$response,
      family = "percent_effect_abs",
      variable = paste0("percent_effect_abs[", group_index[1], "]"),
      mean = mean(percent_effect_abs),
      median = median(percent_effect_abs),
      sd = sd(percent_effect_abs),
      mad = mad(percent_effect_abs),
      q5 = quantile(percent_effect_abs, 0.05),
      q95 = quantile(percent_effect_abs, 0.95),
      run_dir = fit_dir,
      .groups = "drop"
    ) %>%
    left_join(beta_summary, by = c("group_index", "antibiotic_group")) %>%
    select(
      target_gene, sigma_source_requested, sigma_source_used, start_rule,
      outcome_scale, design_set, response, family, variable, group_index, antibiotic_group,
      mean, median, sd, mad, q5, q95, rhat, ess_bulk, ess_tail, run_dir
    )

  beta_effect
}

make_init <- function(data) {
  function(chain_id = 1) {
    z_init <- data$y_abs
    z_init[data$abs_censored == 1L] <- data$y_abs[data$abs_censored == 1L] - 0.25
    init <- list(
      beta_abs = rep(0, data$N_abx_groups),
      alpha_abs = 0,
      sigma_process_abs = 0.2,
      sigma_swab_abs = 0.5,
      z_first_abs = z_init[data$patient_first_sample],
      eta_abs = rep(0, data$N_intervals)
    )
    init$beta_raw <- rep(0, data$N_abx_groups)
    init$beta_global_abs <- 0
    init$tau_beta_abs <- min(0.02, data$beta_prior_scale)
    init
  }
}

variant_suffix <- function(outcome_scale, design_set) {
  if (outcome_scale == "absolute" && design_set == "recommended_11") {
    ""
  } else {
    paste0("_", outcome_scale, "_", design_set)
  }
}

available_stan_variables <- function(fit, requested) {
  available <- fit$metadata()$stan_variables
  requested[requested %in% available]
}

log_message("Compiling absolute-change Stan model")
mod <- cmdstan_model(stan_file)

for (gene in genes) {
  bundle_path <- file.path(
    output_root,
    "stan_data_absolute_change",
    paste0(
      "stan_data_absolute_change_",
      gene,
      "_",
      sigma_source,
      "_",
      start_rule,
      variant_suffix(outcome_scale, design_set),
      ".rds"
    )
  )
  if (!file.exists(bundle_path)) stop("Missing Stan data bundle: ", bundle_path)

  bundle <- readRDS(bundle_path)
  stan_data <- bundle$stan_data
  metadata <- bundle$metadata

  fit_name <- paste(
    c(gene, sigma_source, start_rule, outcome_scale, design_set, "absolute_change"),
    collapse = "_"
  )
  fit_dir <- file.path(output_root, "model_fits_absolute_change", run_id, fit_name)
  dir.create(fit_dir, showWarnings = FALSE, recursive = TRUE)

  stan_json <- file.path(fit_dir, "stan_data.json")
  write_stan_json(stan_data, stan_json)

  log_message("Sampling absolute-change model for ", gene)
  fit <- mod$sample(
    data = stan_json,
    seed = seed,
    chains = chains,
    parallel_chains = chains,
    iter_warmup = warmup,
    iter_sampling = iter_sampling,
    adapt_delta = adapt_delta,
    max_treedepth = max_treedepth,
    init = make_init(stan_data),
    output_dir = fit_dir,
    refresh = max(1L, floor(iter / 10))
  )

  saveRDS(fit, file.path(fit_dir, "fit.rds"))
  saveRDS(
    list(
      metadata = metadata,
      run_id = run_id,
      iter = iter,
      warmup = warmup,
      iter_sampling = iter_sampling,
      chains = chains,
      seed = seed,
      start_rule = start_rule,
      outcome_scale = outcome_scale,
      design_set = design_set,
      adapt_delta = adapt_delta,
      max_treedepth = max_treedepth,
      stan_file = stan_file,
      fit_name = fit_name,
      created_at = Sys.time()
    ),
    file.path(fit_dir, "metadata.rds")
  )

  sampler_diag <- fit$sampler_diagnostics(format = "df")
  diag_summary <- fit$diagnostic_summary()
  ebfmi_values <- NA_real_
  if (is.data.frame(diag_summary) && "ebfmi" %in% names(diag_summary)) {
    ebfmi_values <- diag_summary$ebfmi
  } else if (is.list(diag_summary) && "ebfmi" %in% names(diag_summary)) {
    ebfmi_values <- unlist(diag_summary$ebfmi, use.names = FALSE)
  }
  min_ebfmi <- if (any(is.finite(ebfmi_values))) min(ebfmi_values, na.rm = TRUE) else NA_real_

  diagnostic_summary <- tibble(
    target_gene = gene,
    start_rule = start_rule,
    outcome_scale = metadata$outcome_scale %||% outcome_scale,
    design_set = metadata$design_set %||% design_set,
    run_id = run_id,
    iter = iter,
    warmup = warmup,
    iter_sampling = iter_sampling,
    chains = chains,
    divergences = sum(sampler_diag$divergent__),
    max_treedepth_hits = sum(sampler_diag$treedepth__ >= max_treedepth),
    max_treedepth_observed = max(sampler_diag$treedepth__),
    min_ebfmi = min_ebfmi
  )
  write_csv(diagnostic_summary, file.path(fit_dir, "diagnostic_summary.csv"))

  parameter_summary <- fit$summary(
    variables = available_stan_variables(
      fit,
      c(
        "alpha_abs",
        "beta_abs",
        "beta_global_abs",
        "tau_beta_abs",
        "sigma_process_abs",
        "sigma_swab_abs"
      )
    )
  )
  write_csv(parameter_summary, file.path(fit_dir, "posterior_absolute_change_parameter_summary.csv"))

  effect_summary <- summarise_beta_effects(fit, metadata, fit_dir)
  write_csv(effect_summary, file.path(fit_dir, "posterior_absolute_change_effect_summary.csv"))

  log_message("Saved fit outputs to ", fit_dir)
}
