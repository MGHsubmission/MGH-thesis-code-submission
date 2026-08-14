suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
  library(purrr)
  library(stringr)
  library(posterior)
})

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
  }
  normalizePath(getwd())
}

parse_cli_args <- function(defaults = list()) {
  args <- commandArgs(trailingOnly = TRUE)
  out <- defaults
  for (arg in args) {
    if (!startsWith(arg, "--")) next
    kv <- strsplit(sub("^--", "", arg), "=", fixed = TRUE)[[1]]
    key <- kv[[1]]
    value <- if (length(kv) >= 2) paste(kv[-1], collapse = "=") else TRUE
    out[[key]] <- value
  }
  out
}

as_int_arg <- function(x, default) {
  if (is.null(x) || identical(x, "")) return(default)
  as.integer(x)
}

as_num_arg <- function(x, default) {
  if (is.null(x) || identical(x, "")) return(default)
  as.numeric(x)
}

as_bool_arg <- function(x, default = FALSE) {
  if (is.null(x) || identical(x, "")) return(default)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes", "y")
}

script_dir <- get_script_dir()
analysis_root <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)
code_dir <- file.path(analysis_root, "code")
output_root <- file.path(analysis_root, "outputs")
data_path <- file.path(analysis_root, "data", "demo.RData")
grouping_path <- file.path(analysis_root, "data", "antibiotic_grouping.csv")

dir.create(output_root, showWarnings = FALSE, recursive = TRUE)

reference_gene <- "16SrRNA"
target_genes <- c("blaCTXM1", "blaCTXM9")
model_genes <- c(reference_gene, target_genes)
lod_values <- c(blaCTXM1 = 410, blaCTXM9 = 21)
sigma_floor <- 0.0088

load_source_data <- function() {
  if (!file.exists(data_path)) {
    stop("Cannot find canonical source data at: ", data_path)
  }
  env <- new.env(parent = emptyenv())
  load(data_path, envir = env)
  required <- c("long_abxgene", "sw_df", "b1set", "b2")
  missing <- setdiff(required, ls(env))
  if (length(missing) > 0) {
    stop("Missing required objects from RData: ", paste(missing, collapse = ", "))
  }
  as.list(env)[required]
}

normalize_antibiotic_name <- function(x) {
  x %>%
    tolower() %>%
    trimws() %>%
    gsub("_", "/", ., fixed = TRUE) %>%
    gsub("\\.", "/", .) %>%
    gsub("metrodinazole", "metronidazole", ., fixed = TRUE) %>%
    gsub("imipenem/cilastatin", "imipenem/cilastin", ., fixed = TRUE)
}

get_antibiotic_columns <- function(long_abxgene) {
  gene_cols <- grep("^bla", names(long_abxgene), value = TRUE)
  metadata_cols <- c(
    "patient_id", "Date", "sample_take", "s_num", "sample_name",
    "dayisbefore_swab", "catname", "day", "samplingday", reference_gene
  )
  abx_cols <- setdiff(names(long_abxgene), c(metadata_cols, gene_cols))
  abx_cols <- abx_cols[vapply(long_abxgene[abx_cols], is.numeric, logical(1))]
  abx_cols[colSums(long_abxgene[abx_cols] == 1, na.rm = TRUE) > 0]
}

predict_sigma <- function(spline, x) {
  pmax(as.numeric(predict(spline, x)$y), sigma_floor)
}

write_checkpoint <- function(checks, path) {
  checkpoint <- tibble(
    checkpoint = names(checks),
    passed = vapply(checks, isTRUE, logical(1))
  )
  write_csv(checkpoint, path)
  if (!all(checkpoint$passed)) {
    failed <- checkpoint$checkpoint[!checkpoint$passed]
    stop("Failed checkpoint(s): ", paste(failed, collapse = ", "))
  }
  invisible(checkpoint)
}

log_message <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", ...)
}
