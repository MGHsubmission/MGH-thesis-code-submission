script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file)), "00_common.R"))

args <- parse_cli_args(list(write_audit = "false"))
write_audit <- as_bool_arg(args$write_audit, FALSE)

out_dir <- file.path(output_root, "prepared_data")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

dat <- load_source_data()
long_abxgene <- dat$long_abxgene %>%
  mutate(Date = as.Date(Date))
sw_df <- dat$sw_df %>%
  ungroup() %>%
  mutate(Date = as.Date(Date))

samples <- long_abxgene %>%
  filter(sample_take == 1) %>%
  arrange(patient_id, Date, s_num, sample_name) %>%
  mutate(
    sample_index = row_number(),
    patient_index = dense_rank(patient_id),
    y_16SrRNA = log10(.data[[reference_gene]]),
    y_blaCTXM1 = log10(blaCTXM1),
    y_blaCTXM9 = log10(blaCTXM9),
    blaCTXM1_censored = as.integer(blaCTXM1 == lod_values[["blaCTXM1"]]),
    blaCTXM9_censored = as.integer(blaCTXM9 == lod_values[["blaCTXM9"]])
  )

duplicate_rows <- samples %>%
  count(patient_id, Date) %>%
  filter(n > 1)

missing_target_counts <- samples %>%
  summarise(
    missing_16SrRNA = sum(is.na(.data[[reference_gene]])),
    missing_blaCTXM1 = sum(is.na(blaCTXM1)),
    missing_blaCTXM9 = sum(is.na(blaCTXM9))
  )

non_positive_counts <- samples %>%
  summarise(
    non_positive_16SrRNA = sum(.data[[reference_gene]] <= 0, na.rm = TRUE),
    non_positive_blaCTXM1 = sum(blaCTXM1 <= 0, na.rm = TRUE),
    non_positive_blaCTXM9 = sum(blaCTXM9 <= 0, na.rm = TRUE)
  )

patient_first_sample <- samples %>%
  group_by(patient_id, patient_index) %>%
  slice_min(Date, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(patient_index) %>%
  transmute(patient_id, patient_index, sample_index)

lod_patient_summary <- map_dfr(target_genes, function(gene) {
  samples %>%
    group_by(patient_id) %>%
    group_modify(function(.x, .y) {
      censored <- .x[[gene]] == lod_values[[gene]]
      first_detected_pos <- match(TRUE, !censored)
      detected_pos <- which(!censored)
      lod_pos <- which(censored)
      has_real_lod_real <- any(vapply(
        lod_pos,
        function(i) any(detected_pos < i) && any(detected_pos > i),
        logical(1)
      ))

      tibble(
        gene = gene,
        n_records = nrow(.x),
        lod_records = sum(censored),
        detected_records = sum(!censored),
        first_is_lod = censored[1],
        all_lod = all(censored),
        leading_lod_records = if_else(is.na(first_detected_pos), nrow(.x), first_detected_pos - 1L),
        later_lod_records = if_else(
          is.na(first_detected_pos),
          0L,
          sum(censored[seq_along(censored) > first_detected_pos])
        ),
        has_real_lod_real = has_real_lod_real
      )
    }) %>%
    ungroup()
})

lod_pattern_summary <- lod_patient_summary %>%
  group_by(gene) %>%
  summarise(
    patients = n(),
    patients_first_lod = sum(first_is_lod),
    patients_all_lod = sum(all_lod),
    patients_lod_then_detected = sum(first_is_lod & !all_lod),
    leading_lod_records = sum(leading_lod_records),
    patients_lod_after_first_detected = sum(later_lod_records > 0),
    later_lod_records = sum(later_lod_records),
    patients_real_lod_real = sum(has_real_lod_real),
    .groups = "drop"
  )

intervals <- samples %>%
  arrange(patient_id, Date, s_num, sample_name) %>%
  group_by(patient_id, patient_index) %>%
  mutate(
    sample_before = lag(sample_index),
    date_before = lag(Date),
    sample_name_before = lag(sample_name),
    delta_t = as.numeric(Date - date_before)
  ) %>%
  ungroup() %>%
  filter(!is.na(sample_before)) %>%
  transmute(
    interval_index = row_number(),
    patient_id,
    patient_index,
    sample_before = as.integer(sample_before),
    sample_after = as.integer(sample_index),
    date_before,
    date_after = Date,
    sample_name_before,
    sample_name_after = sample_name,
    delta_t
  )

sw_samples <- sw_df %>%
  arrange(patient_id, Date, s_num, sample_name) %>%
  select(swab_id, patient_id, Date, s_num, sample_name, catname)

sw_match <- samples %>%
  select(patient_id, Date, s_num, sample_name, catname) %>%
  left_join(
    sw_samples,
    by = c("patient_id", "Date", "s_num", "sample_name", "catname"),
    relationship = "one-to-one"
  )

source_counts <- tibble(
  item = c(
    "patient_days",
    "stool_samples",
    "patients",
    "within_patient_intervals",
    "blaCTXM1_lod_rows",
    "blaCTXM9_lod_rows"
  ),
  count = c(
    nrow(long_abxgene),
    nrow(samples),
    n_distinct(samples$patient_id),
    nrow(intervals),
    sum(samples$blaCTXM1_censored),
    sum(samples$blaCTXM9_censored)
  )
)

prepared <- list(
  samples = samples,
  intervals = intervals,
  patient_first_sample = patient_first_sample,
  sw_match = sw_match,
  source_counts = source_counts,
  missing_target_counts = missing_target_counts,
  non_positive_counts = non_positive_counts,
  duplicate_rows = duplicate_rows,
  lod_patient_summary = lod_patient_summary,
  lod_pattern_summary = lod_pattern_summary
)

checks <- list(
  sample_dates_available = all(!is.na(samples$Date)),
  no_duplicate_patient_date_samples = nrow(duplicate_rows) == 0,
  every_modelled_sample_has_targets = all(missing_target_counts == 0),
  all_modelled_targets_positive = all(non_positive_counts == 0),
  positive_interval_delta_t = nrow(intervals) == 0 || all(intervals$delta_t > 0),
  non_empty_sample_set = nrow(samples) > 0,
  interval_count_matches_longitudinal_structure =
    nrow(intervals) == nrow(samples) - n_distinct(samples$patient_id),
  sw_df_match_complete = all(!is.na(sw_match$swab_id))
)

write_csv(source_counts, file.path(out_dir, "source_counts.csv"))
write_csv(missing_target_counts, file.path(out_dir, "missing_target_counts.csv"))
write_csv(non_positive_counts, file.path(out_dir, "non_positive_counts.csv"))
write_csv(lod_pattern_summary, file.path(out_dir, "lod_pattern_summary.csv"))
if (write_audit) {
  write_csv(duplicate_rows, file.path(out_dir, "duplicate_patient_date_rows.csv"))
  write_csv(samples, file.path(out_dir, "model_samples.csv"))
  write_csv(intervals, file.path(out_dir, "model_intervals.csv"))
  write_csv(patient_first_sample, file.path(out_dir, "patient_first_sample.csv"))
  write_csv(lod_patient_summary, file.path(out_dir, "lod_pattern_by_patient.csv"))
}
write_checkpoint(checks, file.path(out_dir, "checkpoint_01_prepare.csv"))
saveRDS(prepared, file.path(out_dir, "prepared_absolute_qpcr_data.rds"))

log_message("Prepared ", nrow(samples), " samples and ", nrow(intervals), " intervals in ", out_dir)
if (!write_audit) log_message("Skipped large audit CSVs; rerun with --write_audit=true to write them.")
