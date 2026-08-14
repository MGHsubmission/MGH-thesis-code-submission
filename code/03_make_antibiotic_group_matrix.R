script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file)), "00_common.R"))

args <- parse_cli_args(list(write_audit = "false"))
write_audit <- as_bool_arg(args$write_audit, FALSE)

prepared_path <- file.path(output_root, "prepared_data", "prepared_absolute_qpcr_data.rds")
if (!file.exists(prepared_path)) {
  stop("Run 01_prepare_absolute_data.R first.")
}
if (!file.exists(grouping_path)) {
  stop("Cannot find grouping file at: ", grouping_path)
}

out_dir <- file.path(output_root, "antibiotic_group_matrix")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

prepared <- readRDS(prepared_path)
dat <- load_source_data()
long_abxgene <- dat$long_abxgene %>%
  mutate(Date = as.Date(Date))
intervals <- prepared$intervals

abx_cols <- get_antibiotic_columns(long_abxgene)

grouping <- read_csv(grouping_path, show_col_types = FALSE) %>%
  transmute(
    original_antibiotic,
    normalized_antibiotic,
    recommended_group,
    fallback_collapsed_group,
    model_note,
    antibiotic_key = normalize_antibiotic_name(original_antibiotic)
  )

abx_lookup <- tibble(
  antibiotic = abx_cols,
  antibiotic_key = normalize_antibiotic_name(abx_cols)
) %>%
  left_join(grouping, by = "antibiotic_key")

missing_group <- abx_lookup %>%
  filter(is.na(recommended_group))

if (nrow(missing_group) > 0) {
  stop(
    "The following antibiotic columns are missing from grouping/antibiotic_grouping.csv: ",
    paste(missing_group$antibiotic, collapse = ", ")
  )
}

recommended_order <- c(
  "Carbapenems",
  "Broad beta-lactam/BLI",
  "Extended-spectrum cephalosporins",
  "Aminoglycosides",
  "Fluoroquinolones",
  "Polymyxins",
  "Narrow/older beta-lactams",
  "Glycopeptide/oxazolidinone anti-Gram-positive agents",
  "Tetracycline/glycylcycline",
  "Lincosamide/nitroimidazole gut-active agents",
  "Other/sparse agents"
)

abx_lookup <- abx_lookup %>%
  mutate(
    source_recommended_group = recommended_group,
    recommended_group = if_else(
      !is.na(recommended_group) & recommended_group %in% recommended_order,
      recommended_group,
      "Other/sparse agents"
    )
  )

group_levels <- recommended_order[recommended_order %in% unique(abx_lookup$recommended_group)]
extra_levels <- setdiff(sort(unique(abx_lookup$recommended_group)), group_levels)
group_levels <- c(group_levels, extra_levels)

abx_daily <- long_abxgene %>%
  select(patient_id, Date, all_of(abx_cols)) %>%
  pivot_longer(all_of(abx_cols), names_to = "antibiotic", values_to = "exposed") %>%
  filter(exposed == 1) %>%
  left_join(abx_lookup %>% select(antibiotic, recommended_group), by = "antibiotic")

group_daily <- abx_daily %>%
  distinct(patient_id, Date, recommended_group) %>%
  mutate(recommended_group = factor(recommended_group, levels = group_levels))

interval_long <- intervals %>%
  select(interval_index, patient_id, date_before, date_after) %>%
  left_join(group_daily, by = "patient_id", relationship = "many-to-many") %>%
  filter(Date > date_before, Date <= date_after) %>%
  count(interval_index, recommended_group, name = "exposure_days") %>%
  complete(
    interval_index = intervals$interval_index,
    recommended_group = factor(group_levels, levels = group_levels),
    fill = list(exposure_days = 0)
  ) %>%
  arrange(interval_index, recommended_group)

interval_wide <- interval_long %>%
  mutate(recommended_group = as.character(recommended_group)) %>%
  pivot_wider(
    names_from = recommended_group,
    values_from = exposure_days,
    values_fill = 0
  ) %>%
  arrange(interval_index)

abx_group_matrix <- as.matrix(interval_wide[, group_levels, drop = FALSE])
storage.mode(abx_group_matrix) <- "double"

daily_antibiotic_count <- long_abxgene %>%
  select(patient_id, Date, all_of(abx_cols)) %>%
  mutate(any_antibiotic_column_days = rowSums(across(all_of(abx_cols), ~ .x == 1), na.rm = TRUE)) %>%
  select(patient_id, Date, any_antibiotic_column_days)

exposure_check <- intervals %>%
  rowwise() %>%
  mutate(
    direct_any_drug_days = sum(
      daily_antibiotic_count$patient_id == patient_id &
        daily_antibiotic_count$Date > date_before &
        daily_antibiotic_count$Date <= date_after &
        daily_antibiotic_count$any_antibiotic_column_days > 0
    ),
    direct_group_days = sum(
      group_daily$patient_id == patient_id &
        group_daily$Date > date_before &
        group_daily$Date <= date_after
    ),
    matrix_any_group_days = sum(abx_group_matrix[interval_index, ] > 0),
    matrix_group_days = sum(abx_group_matrix[interval_index, ])
  ) %>%
  ungroup() %>%
  select(
    interval_index,
    patient_id,
    date_before,
    date_after,
    direct_any_drug_days,
    direct_group_days,
    matrix_any_group_days,
    matrix_group_days
  )

group_summary <- group_daily %>%
  group_by(recommended_group) %>%
  summarise(
    exposed_patients = n_distinct(patient_id),
    exposed_patient_days = n(),
    .groups = "drop"
  ) %>%
  mutate(recommended_group = as.character(recommended_group)) %>%
  right_join(tibble(recommended_group = group_levels), by = "recommended_group") %>%
  mutate(
    exposed_patients = replace_na(exposed_patients, 0L),
    exposed_patient_days = replace_na(exposed_patient_days, 0L)
  ) %>%
  arrange(match(recommended_group, group_levels))

write_csv(abx_lookup, file.path(out_dir, "antibiotic_group_lookup.csv"))
write_csv(group_summary, file.path(out_dir, "antibiotic_group_daily_summary.csv"))
if (write_audit) {
  write_csv(interval_long, file.path(out_dir, "antibiotic_group_interval_long.csv"))
  write_csv(interval_wide, file.path(out_dir, "antibiotic_group_interval_matrix.csv"))
  write_csv(exposure_check, file.path(out_dir, "interval_exposure_sum_audit.csv"))
}

saveRDS(
  list(
    abx_group_matrix = abx_group_matrix,
    group_levels = group_levels,
    interval_long = interval_long,
    interval_wide = interval_wide,
    abx_lookup = abx_lookup,
    group_summary = group_summary,
    exposure_check = exposure_check
  ),
  file.path(out_dir, "antibiotic_group_matrix.rds")
)

checks <- list(
  matrix_rows_match_intervals = nrow(abx_group_matrix) == nrow(intervals),
  matrix_columns_match_groups = ncol(abx_group_matrix) == length(group_levels),
  no_missing_matrix_values = all(!is.na(abx_group_matrix)),
  matrix_exposure_matches_direct_group_days = all(exposure_check$matrix_group_days == exposure_check$direct_group_days),
  at_least_one_group = length(group_levels) > 0
)
write_checkpoint(checks, file.path(out_dir, "checkpoint_03_antibiotic_matrix.csv"))

log_message("Built antibiotic group matrix with ", length(group_levels), " groups in ", out_dir)
if (!write_audit) log_message("Skipped interval-level audit CSVs; rerun with --write_audit=true to write them.")
