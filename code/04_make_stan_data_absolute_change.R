script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file)), "00_common.R"))

args <- parse_cli_args(list(
  gene = "all",
  sigma_source = "pooled",
  start_rule = "all",
  outcome_scale = "absolute",
  design_set = "recommended_11",
  alpha_prior_scale = "0.05",
  beta_prior_scale = "0.10",
  sigma_process_prior_scale = "0.75",
  sigma_swab_prior_scale = "1.00"
))

prepared_path <- file.path(output_root, "prepared_data", "prepared_absolute_qpcr_data.rds")
spline_path <- file.path(output_root, "qpcr_sigma_spline", "qpcr_sigma_splines.rds")
matrix_path <- file.path(output_root, "antibiotic_group_matrix", "antibiotic_group_matrix.rds")

for (path in c(prepared_path, spline_path, matrix_path)) {
  if (!file.exists(path)) stop("Missing prerequisite output: ", path)
}

prepared <- readRDS(prepared_path)
spline_obj <- readRDS(spline_path)
matrix_obj <- readRDS(matrix_path)
dat <- load_source_data()
long_abxgene <- dat$long_abxgene %>%
  mutate(Date = as.Date(Date))

genes_to_build <- if (args$gene == "all") target_genes else strsplit(args$gene, ",", fixed = TRUE)[[1]]
sigma_sources <- strsplit(args$sigma_source, ",", fixed = TRUE)[[1]]
start_rule <- args$start_rule
if (!start_rule %in% c("all", "first_detected")) {
  stop("Unsupported start_rule: ", start_rule, ". Use 'all' or 'first_detected'.")
}
outcome_scale <- args$outcome_scale
if (!outcome_scale %in% c("absolute", "relative_16s")) {
  stop("Unsupported outcome_scale: ", outcome_scale, ". Use 'absolute' or 'relative_16s'.")
}
design_set <- args$design_set
if (!design_set %in% c(
  "recommended_11",
  "fallback_collapsed",
  "primary_5",
  "primary_5_plus_other",
  "primary_3",
  "primary_3_plus_other"
)) {
  stop("Unsupported design_set: ", design_set)
}
alpha_prior_scale <- as_num_arg(args$alpha_prior_scale, 0.05)
beta_prior_scale <- as_num_arg(args$beta_prior_scale, 0.10)
sigma_process_prior_scale <- as_num_arg(args$sigma_process_prior_scale, 0.75)
sigma_swab_prior_scale <- as_num_arg(args$sigma_swab_prior_scale, 1.00)

out_dir <- file.path(output_root, "stan_data_absolute_change")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

samples <- prepared$samples %>%
  arrange(sample_index)
intervals <- prepared$intervals
recommended_matrix <- matrix_obj$abx_group_matrix
recommended_levels <- matrix_obj$group_levels

primary_5_groups <- c(
  "Broad beta-lactam/BLI",
  "Carbapenems",
  "Polymyxins",
  "Narrow/older beta-lactams",
  "Extended-spectrum cephalosporins"
)
primary_3_groups <- c("Broad beta-lactam/BLI", "Carbapenems", "Polymyxins")

make_subset_plus_other <- function(groups, plus_other) {
  present <- groups[groups %in% recommended_levels]
  mat <- recommended_matrix[, present, drop = FALSE]
  levels <- present
  if (plus_other) {
    other_groups <- setdiff(recommended_levels, present)
    mat <- cbind(mat, "Other antibiotic groups" = rowSums(recommended_matrix[, other_groups, drop = FALSE]))
    levels <- c(levels, "Other antibiotic groups")
  }
  storage.mode(mat) <- "double"
  list(matrix = mat, group_levels = levels)
}

make_fallback_design <- function() {
  abx_cols <- get_antibiotic_columns(long_abxgene)
  grouping <- read_csv(grouping_path, show_col_types = FALSE) %>%
    transmute(
      original_antibiotic,
      antibiotic_key = normalize_antibiotic_name(original_antibiotic),
      model_group = fallback_collapsed_group
    )

  abx_lookup <- tibble(
    antibiotic = abx_cols,
    antibiotic_key = normalize_antibiotic_name(abx_cols)
  ) %>%
    left_join(grouping, by = "antibiotic_key") %>%
    mutate(model_group = replace_na(model_group, "Other/sparse agents"))

  group_levels <- abx_lookup %>%
    distinct(model_group) %>%
    pull(model_group) %>%
    sort()

  group_daily <- long_abxgene %>%
    select(patient_id, Date, all_of(abx_cols)) %>%
    pivot_longer(all_of(abx_cols), names_to = "antibiotic", values_to = "exposed") %>%
    filter(exposed == 1) %>%
    left_join(abx_lookup %>% select(antibiotic, model_group), by = "antibiotic") %>%
    distinct(patient_id, Date, model_group)

  interval_long <- intervals %>%
    select(interval_index, patient_id, date_before, date_after) %>%
    left_join(group_daily, by = "patient_id", relationship = "many-to-many") %>%
    filter(Date > date_before, Date <= date_after) %>%
    count(interval_index, model_group, name = "exposure_days") %>%
    complete(
      interval_index = intervals$interval_index,
      model_group = factor(group_levels, levels = group_levels),
      fill = list(exposure_days = 0)
    ) %>%
    arrange(interval_index, model_group)

  interval_wide <- interval_long %>%
    mutate(model_group = as.character(model_group)) %>%
    pivot_wider(names_from = model_group, values_from = exposure_days, values_fill = 0) %>%
    arrange(interval_index)

  mat <- as.matrix(interval_wide[, group_levels, drop = FALSE])
  storage.mode(mat) <- "double"
  list(matrix = mat, group_levels = group_levels)
}

design <- switch(
  design_set,
  recommended_11 = list(matrix = recommended_matrix, group_levels = recommended_levels),
  fallback_collapsed = make_fallback_design(),
  primary_5 = make_subset_plus_other(primary_5_groups, plus_other = FALSE),
  primary_5_plus_other = make_subset_plus_other(primary_5_groups, plus_other = TRUE),
  primary_3 = make_subset_plus_other(primary_3_groups, plus_other = FALSE),
  primary_3_plus_other = make_subset_plus_other(primary_3_groups, plus_other = TRUE)
)
abx_group_matrix_all <- design$matrix
group_levels <- design$group_levels

resolve_spline <- function(gene, sigma_source) {
  source_name <- if (sigma_source == "gene") gene else sigma_source
  if (!source_name %in% names(spline_obj$splines)) {
    stop("Unknown sigma source: ", sigma_source, " resolved to ", source_name)
  }
  list(source_name = source_name, spline = spline_obj$splines[[source_name]])
}

make_observation_data <- function(gene_samples, gene, sigma_source, resolved) {
  lod_value <- lod_values[[gene]]
  observed_value <- gene_samples[[gene]]
  abs_censored <- as.integer(observed_value == lod_value)
  sigma_eval_value <- ifelse(abs_censored == 1L, lod_value, observed_value)
  sigma_target_obs <- predict_sigma(resolved$spline, log10(sigma_eval_value))

  if (outcome_scale == "absolute") {
    y_obs <- log10(observed_value)
    sigma_obs <- sigma_target_obs
    response <- "log10_absolute_gene_load"
  } else {
    ref_value <- gene_samples[[reference_gene]]
    sigma_ref_obs <- predict_sigma(spline_obj$splines[[reference_gene]], log10(ref_value))
    y_obs <- log10(observed_value) - log10(ref_value)
    sigma_obs <- sqrt(sigma_target_obs^2 + sigma_ref_obs^2)
    response <- "log10_target_gene_load_minus_log10_16SrRNA"
  }

  uncensored_y <- y_obs[abs_censored == 0L & is.finite(y_obs)]
  prior_y <- if (length(uncensored_y) >= 10) uncensored_y else y_obs[is.finite(y_obs)]
  prior_sd <- sd(prior_y)
  if (!is.finite(prior_sd)) prior_sd <- 1.5

  list(
    y_obs = as.numeric(y_obs),
    sigma_obs = as.numeric(sigma_obs),
    abs_censored = abs_censored,
    response = response,
    z_first_prior_mean = median(prior_y),
    z_first_prior_sd = max(1.5, prior_sd)
  )
}

build_gene_frames <- function(samples, intervals, abx_group_matrix_all, gene, start_rule) {
  model_samples <- samples %>%
    arrange(patient_id, Date, s_num, sample_name)

  if (start_rule == "first_detected") {
    first_detected <- model_samples %>%
      group_by(patient_id) %>%
      filter(.data[[gene]] != lod_values[[gene]]) %>%
      slice(1) %>%
      ungroup() %>%
      transmute(
        patient_id,
        first_detected_original_sample_index = sample_index
      )

    model_samples <- model_samples %>%
      inner_join(first_detected, by = "patient_id") %>%
      filter(sample_index >= first_detected_original_sample_index)
  }

  if (nrow(model_samples) == 0) {
    stop("No samples left after applying start_rule=", start_rule, " for ", gene)
  }

  model_samples <- model_samples %>%
    arrange(patient_id, Date, s_num, sample_name) %>%
    mutate(
      original_sample_index = sample_index,
      patient_index = dense_rank(patient_id),
      sample_index = row_number()
    )

  sample_map <- model_samples %>%
    select(original_sample_index, sample_index, patient_index)

  model_intervals <- intervals %>%
    transmute(
      original_interval_index = interval_index,
      patient_id,
      date_before,
      date_after,
      sample_name_before,
      sample_name_after,
      delta_t,
      original_sample_before = sample_before,
      original_sample_after = sample_after
    ) %>%
    inner_join(
      sample_map %>%
        transmute(
          original_sample_before = original_sample_index,
          sample_before = sample_index,
          patient_index_before = patient_index
        ),
      by = "original_sample_before"
    ) %>%
    inner_join(
      sample_map %>%
        transmute(
          original_sample_after = original_sample_index,
          sample_after = sample_index,
          patient_index_after = patient_index
        ),
      by = "original_sample_after"
    ) %>%
    filter(patient_index_before == patient_index_after) %>%
    arrange(patient_id, date_before, date_after, sample_name_after) %>%
    mutate(
      interval_index = row_number(),
      patient_index = patient_index_after
    ) %>%
    select(
      interval_index,
      original_interval_index,
      patient_id,
      patient_index,
      sample_before,
      sample_after,
      date_before,
      date_after,
      sample_name_before,
      sample_name_after,
      delta_t
    )

  if (nrow(model_intervals) == 0) {
    stop("No intervals left after applying start_rule=", start_rule, " for ", gene)
  }

  model_matrix <- abx_group_matrix_all[model_intervals$original_interval_index, , drop = FALSE]
  storage.mode(model_matrix) <- "double"

  patient_first_sample <- model_samples %>%
    group_by(patient_id, patient_index) %>%
    slice(1) %>%
    ungroup() %>%
    arrange(patient_index) %>%
    transmute(patient_id, patient_index, sample_index)

  original_sample_count <- nrow(samples)
  model_sample_count <- nrow(model_samples)
  original_patient_count <- n_distinct(samples$patient_id)
  model_patient_count <- n_distinct(model_samples$patient_id)

  start_summary <- tibble(
    start_rule = start_rule,
    original_samples = original_sample_count,
    model_samples = model_sample_count,
    dropped_samples = original_sample_count - model_sample_count,
    original_patients = original_patient_count,
    model_patients = model_patient_count,
    dropped_patients = original_patient_count - model_patient_count
  )

  list(
    samples = model_samples,
    intervals = model_intervals,
    patient_first_sample = patient_first_sample,
    abx_group_matrix = model_matrix,
    start_summary = start_summary
  )
}

for (gene in genes_to_build) {
  if (!gene %in% target_genes) stop("Unsupported target gene: ", gene)

  gene_frames <- build_gene_frames(samples, intervals, abx_group_matrix_all, gene, start_rule)
  gene_samples <- gene_frames$samples
  gene_intervals <- gene_frames$intervals
  gene_patient_first_sample <- gene_frames$patient_first_sample
  abx_group_matrix <- gene_frames$abx_group_matrix

  lod_value <- lod_values[[gene]]
  observed_value <- gene_samples[[gene]]

  for (sigma_source in sigma_sources) {
    resolved <- resolve_spline(gene, sigma_source)
    observation <- make_observation_data(gene_samples, gene, sigma_source, resolved)

    stan_data <- list(
      run_estimation = 1L,
      N_samples = nrow(gene_samples),
      N_intervals = nrow(gene_intervals),
      N_patients = nrow(gene_patient_first_sample),
      N_abx_groups = length(group_levels),
      patient_first_sample = as.integer(gene_patient_first_sample$sample_index),
      sample_before = as.integer(gene_intervals$sample_before),
      sample_after = as.integer(gene_intervals$sample_after),
      delta_t = as.numeric(gene_intervals$delta_t),
      abx_group_matrix = abx_group_matrix,
      y_abs = observation$y_obs,
      sigma_abs_obs = observation$sigma_obs,
      abs_censored = as.integer(observation$abs_censored),
      z_first_prior_mean = observation$z_first_prior_mean,
      z_first_prior_sd = observation$z_first_prior_sd,
      alpha_prior_scale = alpha_prior_scale,
      beta_prior_scale = beta_prior_scale,
      sigma_process_prior_scale = sigma_process_prior_scale,
      sigma_swab_prior_scale = sigma_swab_prior_scale
    )

    checks <- list(
      positive_delta_t = all(stan_data$delta_t > 0),
      finite_y_abs = all(is.finite(stan_data$y_abs)),
      positive_sigma_abs = all(stan_data$sigma_abs_obs > 0),
      abs_censored_matches_lod_rule = identical(stan_data$abs_censored, as.integer(observed_value == lod_value)),
      matrix_rows_match_intervals = nrow(stan_data$abx_group_matrix) == stan_data$N_intervals,
      matrix_columns_match_groups = ncol(stan_data$abx_group_matrix) == stan_data$N_abx_groups,
      patient_first_sample_count = length(stan_data$patient_first_sample) == stan_data$N_patients,
      finite_z_first_prior_mean = is.finite(stan_data$z_first_prior_mean),
      positive_z_first_prior_sd = stan_data$z_first_prior_sd > 0
    )

    default_variant <- outcome_scale == "absolute" && design_set == "recommended_11"
    variant_suffix <- if (default_variant) "" else paste0("_", outcome_scale, "_", design_set)
    stem <- paste0(paste(gene, sigma_source, start_rule, sep = "_"), variant_suffix)
    write_checkpoint(checks, file.path(out_dir, paste0("checkpoint_04_absolute_change_", stem, ".csv")))

    bundle <- list(
      stan_data = stan_data,
      metadata = list(
        target_gene = gene,
        lod_value = lod_value,
        sigma_source_requested = sigma_source,
        sigma_source_used = resolved$source_name,
        start_rule = start_rule,
        outcome_scale = outcome_scale,
        design_set = design_set,
        start_summary = gene_frames$start_summary,
        sigma_floor = sigma_floor,
        group_levels = group_levels,
        response = observation$response,
        interval_estimand = "z_after_minus_z_before",
        z_first_prior_mean = observation$z_first_prior_mean,
        z_first_prior_sd = observation$z_first_prior_sd,
        alpha_prior_scale = alpha_prior_scale,
        beta_prior_scale = beta_prior_scale,
        sigma_process_prior_scale = sigma_process_prior_scale,
        sigma_swab_prior_scale = sigma_swab_prior_scale,
        created_at = Sys.time()
      ),
      samples = gene_samples,
      intervals = gene_intervals,
      patient_first_sample = gene_patient_first_sample
    )

    saveRDS(bundle, file.path(out_dir, paste0("stan_data_absolute_change_", stem, ".rds")))
    write_csv(
      tibble(
        target_gene = gene,
        start_rule = start_rule,
        outcome_scale = outcome_scale,
        design_set = design_set,
        sigma_source_requested = sigma_source,
        sigma_source_used = resolved$source_name,
        N_samples = stan_data$N_samples,
        N_intervals = stan_data$N_intervals,
        N_patients = stan_data$N_patients,
        N_abx_groups = stan_data$N_abx_groups,
        censored_samples = sum(stan_data$abs_censored),
        detected_samples = stan_data$N_samples - sum(stan_data$abs_censored),
        dropped_samples = gene_frames$start_summary$dropped_samples,
        dropped_patients = gene_frames$start_summary$dropped_patients,
        min_log10_abs = min(stan_data$y_abs),
        median_log10_abs = median(stan_data$y_abs),
        max_log10_abs = max(stan_data$y_abs),
        median_sigma_abs_obs = median(stan_data$sigma_abs_obs),
        z_first_prior_mean = stan_data$z_first_prior_mean,
        z_first_prior_sd = stan_data$z_first_prior_sd,
        beta_prior_scale = stan_data$beta_prior_scale
      ),
      file.path(out_dir, paste0("stan_data_absolute_change_summary_", stem, ".csv"))
    )

    log_message("Wrote absolute-change Stan data bundle: ", stem)
  }
}
