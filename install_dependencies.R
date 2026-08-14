#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
install_cmdstan <- any(args == "--install_cmdstan=true")

cran_packages <- c(
  "posterior", "dplyr", "tidyr", "readr", "tibble", "purrr", "stringr"
)
missing_cran <- cran_packages[
  !vapply(cran_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_cran)) {
  install.packages(missing_cran, repos = "https://cloud.r-project.org")
}

if (!requireNamespace("cmdstanr", quietly = TRUE)) {
  install.packages(
    "cmdstanr",
    repos = c("https://stan-dev.r-universe.dev", "https://cloud.r-project.org")
  )
}

if (install_cmdstan) {
  cmdstanr::install_cmdstan(version = "2.38.0")
}

message("Dependency setup complete. Run `Rscript run_analysis.R --mode=preflight`.")
