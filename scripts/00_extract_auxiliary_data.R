#!/usr/bin/env Rscript

# One-time provenance script used to replace the 129 MB Shiny workspace with
# only the auxiliary records used in this study. The resulting CSV files are
# committed to the repository, so ordinary users do not need GBD.Rdata.

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
repo_root <- normalizePath(if (length(args) >= 1L) args[[1]] else ".",
                           winslash = "/", mustWork = TRUE)
source_rdata <- if (length(args) >= 2L) args[[2]] else
  file.path(repo_root, "..", "..", "R", "GBD.Rdata")
source_rdata <- normalizePath(source_rdata, winslash = "/", mustWork = TRUE)

load(source_rdata)
required <- c("population", "GBDpop1990_2100", "age_stand", "dfage")
missing_objects <- setdiff(required, ls())
if (length(missing_objects)) {
  stop("Missing objects in GBD.Rdata: ", paste(missing_objects, collapse = ", "))
}

out <- file.path(repo_root, "data", "auxiliary")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
model_age_ids <- c(10:20, 30:32, 235)

historical_population <- as.data.table(population)[
  location_id == 6 & location_name == "China" & sex_name == "Both" &
    age_id %in% model_age_ids & year %in% 1990:2023,
  .(location_id, location_name, sex_id, sex_name, age_id, age_name, year,
    population = val)
]
setorder(historical_population, year, age_id)
fwrite(historical_population,
       file.path(out, "population_gbd2023_china_both_1990_2023.csv"))

forecast_population <- as.data.table(GBDpop1990_2100)[
  location_id == 6 & location_name == "China" & sex_name == "Both" &
    age_id %in% model_age_ids & year %in% 1990:2035,
  .(location_id, location_name, sex_name, age_id, age_name, year,
    population = val)
]
setorder(forecast_population, year, age_id)
fwrite(forecast_population,
       file.path(out, "population_forecast_china_both_1990_2035.csv"))

fwrite(as.data.table(age_stand),
       file.path(out, "age_standard_weights_source.csv"))
fwrite(as.data.table(dfage), file.path(out, "age_lookup.csv"))

cat("Auxiliary extracts written to", out, "\n")
