#!/usr/bin/env Rscript

# Run from the repository root:
#   Rscript run_all.R
# Optional quick run without computationally intensive BAPC fits:
#   Rscript run_all.R --skip-bapc

args <- commandArgs(trailingOnly = TRUE)
skip_bapc <- "--skip-bapc" %in% args

required_files <- c(
  "data/raw/IHME-GBD_2023_DATA-f52a0ca2-1.csv",
  "data/auxiliary/population_gbd2023_china_both_1990_2023.csv",
  "data/auxiliary/population_forecast_china_both_1990_2035.csv",
  "data/auxiliary/age_standard_weights_source.csv"
)
missing <- required_files[!file.exists(required_files)]
if (length(missing)) stop("Missing required inputs: ", paste(missing, collapse = ", "))

scripts <- c(
  "scripts/00_validate_inputs.R",
  "scripts/01_figure1_burden_2023.R",
  "scripts/02_figure2_joinpoint_cvd.R",
  "scripts/03_figure3_age_sex_pyramid.R",
  "scripts/04_figure4_decomposition.R",
  "scripts/07_table_burden_1990_2023.R"
)
if (!skip_bapc) {
  scripts <- c(scripts,
               "scripts/05_bapc_forecasts_and_figure5.R",
               "scripts/06_bapc_temporal_validation.R")
}
scripts <- c(scripts,
             "scripts/08_capture_software_environment.R",
             "scripts/09_build_repository_manifest.R")

for (script in scripts) {
  message("\n===== Running ", script, " =====")
  sys.source(script, envir = new.env(parent = globalenv()))
}

message("\nAll requested scripts completed successfully.")
