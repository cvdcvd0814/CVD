#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

root <- normalizePath(".", winslash = "/", mustWork = TRUE)
d <- fread(file.path(root, "data", "raw",
                     "IHME-GBD_2023_DATA-f52a0ca2-1.csv"))
out <- file.path(root, "tables")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

number <- d[
  location_name == "China" & year %in% c(1990, 2023) &
    metric_name == "Number" & age_name == "All ages",
  .(cause_name, measure_name, sex_name, year,
    number = val, number_lower = lower, number_upper = upper)
]
rate <- d[
  location_name == "China" & year %in% c(1990, 2023) &
    metric_name == "Rate" & age_name == "Age-standardized",
  .(cause_name, measure_name, sex_name, year,
    ASR = val, ASR_lower = lower, ASR_upper = upper)
]
table_data <- merge(number, rate,
                    by = c("cause_name", "measure_name", "sex_name", "year"),
                    all = TRUE)
setorder(table_data, cause_name, measure_name, sex_name, year)
table_data[, `:=`(
  number_with_95UI = sprintf("%.0f (%.0f, %.0f)", number, number_lower, number_upper),
  ASR_with_95UI = sprintf("%.2f (%.2f, %.2f)", ASR, ASR_lower, ASR_upper)
)]
fwrite(table_data, file.path(out, "Table_burden_1990_2023.csv"))
