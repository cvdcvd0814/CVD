#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

root <- normalizePath(".", winslash = "/", mustWork = TRUE)
d <- fread(file.path(root, "data", "raw",
                     "IHME-GBD_2023_DATA-f52a0ca2-1.csv"))

expected_columns <- c(
  "measure_id", "measure_name", "location_id", "location_name",
  "sex_id", "sex_name", "age_id", "age_name", "cause_id", "cause_name",
  "rei_id", "rei_name", "metric_id", "metric_name", "year", "val",
  "upper", "lower"
)
stopifnot(
  identical(names(d), expected_columns),
  nrow(d) == 25704L,
  identical(sort(unique(d$measure_id)), c(1L, 2L)),
  identical(unique(d$location_id), 6L),
  identical(sort(unique(d$sex_id)), 1:3),
  identical(sort(unique(d$cause_id)), c(491L, 493L, 494L, 502L)),
  identical(unique(d$rei_id), 125L),
  identical(sort(unique(d$metric_id)), c(1L, 3L)),
  identical(range(d$year), c(1990L, 2023L)),
  !anyNA(d[, .(measure_id, location_id, sex_id, age_id, cause_id, rei_id,
               metric_id, year, val)])
)

historical <- fread(file.path(root, "data", "auxiliary",
                              "population_gbd2023_china_both_1990_2023.csv"))
forecast <- fread(file.path(root, "data", "auxiliary",
                            "population_forecast_china_both_1990_2035.csv"))
stopifnot(
  nrow(historical) == 34L * 15L,
  nrow(forecast) == 46L * 15L,
  !anyDuplicated(historical[, .(year, age_id)]),
  !anyDuplicated(forecast[, .(year, age_id)]),
  all(historical$population > 0), all(forecast$population > 0)
)

cat("Input validation passed: 25,704 GBD rows and complete population grids.\n")
