script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file)), "00_common.R"))

args <- parse_cli_args(list(write_audit = "false"))
write_audit <- as_bool_arg(args$write_audit, FALSE)

out_dir <- file.path(output_root, "qpcr_sigma_spline")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

dat <- load_source_data()

rep_qpcr <- bind_rows(
  dat$b1set %>%
    transmute(
      batch = "b1",
      raw_sample_id = as.character(sID),
      raw_replicate = as.character(rep),
      gene = gene,
      copynumber = copynumber
    ),
  dat$b2 %>%
    ungroup() %>%
    transmute(
      batch = "b2",
      raw_sample_id = as.character(sampleID),
      raw_replicate = as.character(replicate),
      gene = gene,
      copynumber = copynumber
    )
) %>%
  mutate(
    sample_key = paste(batch, raw_sample_id, sep = ":"),
    is_quantifiable = !is.na(copynumber) & is.finite(copynumber) & copynumber > 0
  )

replicate_audit <- rep_qpcr %>%
  group_by(batch, sample_key, gene) %>%
  summarise(
    n_rep_recorded = n(),
    n_quantifiable = sum(is_quantifiable),
    n_nonquantifiable = n_rep_recorded - n_quantifiable,
    .groups = "drop"
  )

sigma_training <- rep_qpcr %>%
  filter(is_quantifiable) %>%
  mutate(log10_copy = log10(copynumber)) %>%
  group_by(batch, sample_key, gene) %>%
  summarise(
    mean_log10 = mean(log10_copy),
    sd_log10 = sd(log10_copy),
    n_quantifiable = n(),
    .groups = "drop"
  ) %>%
  filter(n_quantifiable >= 2, is.finite(sd_log10))

if (nrow(sigma_training) < 100) {
  stop("Too few replicate groups with >=2 quantifiable values for a stable qPCR sigma spline.")
}

make_spline <- function(df) {
  if (nrow(df) < 30) {
    stop("Too few rows to build spline for requested subset.")
  }
  smooth.spline(
    x = df$mean_log10,
    y = df$sd_log10,
    df = min(5, max(3, nrow(df) - 1))
  )
}

gene_training <- split(sigma_training, sigma_training$gene)
gene_training <- gene_training[vapply(gene_training, nrow, integer(1)) >= 30]

splines <- c(
  list(pooled = make_spline(sigma_training)),
  lapply(gene_training, make_spline)
)

x_grid <- seq(
  floor(min(sigma_training$mean_log10, na.rm = TRUE)),
  ceiling(max(sigma_training$mean_log10, na.rm = TRUE)),
  length.out = 300
)

spline_predictions <- imap_dfr(splines, function(spline, source) {
  tibble(
    sigma_source = source,
    mean_log10 = x_grid,
    sigma_log10 = predict_sigma(spline, x_grid)
  )
})

audit_counts <- replicate_audit %>%
  count(batch, gene, n_quantifiable, name = "replicate_groups") %>%
  arrange(batch, gene, n_quantifiable)

training_summary <- sigma_training %>%
  group_by(batch, gene) %>%
  summarise(
    training_groups = n(),
    median_mean_log10 = median(mean_log10),
    median_sd_log10 = median(sd_log10),
    q90_sd_log10 = quantile(sd_log10, 0.90),
    .groups = "drop"
  )

if (write_audit) {
  write_csv(audit_counts, file.path(out_dir, "replicate_audit_counts.csv"))
  write_csv(replicate_audit, file.path(out_dir, "replicate_audit_by_sample_gene.csv"))
  write_csv(sigma_training, file.path(out_dir, "sigma_training_groups.csv"))
  write_csv(spline_predictions, file.path(out_dir, "spline_predictions.csv"))
}
write_csv(training_summary, file.path(out_dir, "sigma_training_summary.csv"))
saveRDS(
  list(
    splines = splines,
    replicate_audit = replicate_audit,
    sigma_training = sigma_training,
    audit_counts = audit_counts,
    training_summary = training_summary,
    sigma_floor = sigma_floor
  ),
  file.path(out_dir, "qpcr_sigma_splines.rds")
)

checks <- list(
  enough_pooled_training_groups = nrow(sigma_training) >= 100,
  target_gene_splines_available = all(target_genes %in% names(splines)),
  reference_gene_spline_available = reference_gene %in% names(splines),
  batch_scoped_sample_keys = all(grepl("^(b1|b2):", rep_qpcr$sample_key))
)
write_checkpoint(checks, file.path(out_dir, "checkpoint_02_sigma_spline.csv"))

log_message("Built qPCR sigma splines from ", nrow(sigma_training), " replicate groups in ", out_dir)
if (!write_audit) log_message("Skipped large replicate audit CSVs; rerun with --write_audit=true to write them.")
