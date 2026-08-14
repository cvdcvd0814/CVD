#!/usr/bin/env Rscript

# Temporal validation of the BAPC models used for Figure 5.
#
# Validation design: fit the same model after masking 2019-2023, predict those
# five years using their observed/projected population exposures, and compare
# posterior predictive summaries with the held-out GBD 2023 estimates.

suppressPackageStartupMessages({
  library(BAPC)
  library(data.table)
  library(ggplot2)
})

set.seed(20240814)

root_dir <- normalizePath(getwd())
data_out_dir <- file.path(root_dir, "data", "derived", "bapc_validation")
figure_out_dir <- file.path(root_dir, "figures", "validation")
software_out_dir <- file.path(root_dir, "software")
dir.create(data_out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(software_out_dir, recursive = TRUE, showWarnings = FALSE)

data_file <- file.path(root_dir, "data", "raw",
                       "IHME-GBD_2023_DATA-f52a0ca2-1.csv")
population_file <- file.path(root_dir, "data", "auxiliary",
                             "population_forecast_china_both_1990_2035.csv")
age_standard_file <- file.path(root_dir, "data", "auxiliary",
                               "age_standard_weights_source.csv")
stopifnot(file.exists(data_file), file.exists(population_file),
          file.exists(age_standard_file))

GBDpop1990_2100 <- fread(population_file)
setnames(GBDpop1990_2100, "population", "val")
age_stand <- fread(age_standard_file)
gbd <- fread(data_file)

causes <- c(
  "Cardiovascular diseases",
  "Ischemic heart disease",
  "Stroke",
  "Lower extremity peripheral arterial disease"
)
measures <- c("Deaths", "DALYs (Disability-Adjusted Life Years)")
validation_years <- 2019:2023
all_years <- 1990:2023

# These are the exact priors used by code.R after BAPC::.checkmodel() fills in
# the omitted defaults (initial=4 and scale.model=FALSE).
model_spec <- list(
  age = list(model = "rw2", prior = "loggamma", param = c(1, 0.00005),
             initial = 4, scale.model = FALSE),
  period = list(include = TRUE, model = "rw1", prior = "loggamma",
                param = c(1, 0.00005), initial = 4, scale.model = FALSE),
  cohort = list(include = TRUE, model = "rw2", prior = "loggamma",
                param = c(1, 0.00005), initial = 4, scale.model = FALSE),
  overdis = list(include = TRUE, model = "iid", prior = "loggamma",
                 param = c(1, 0.005), initial = 4)
)

make_standard_weights <- function(age_ids) {
  standard_age_ids <- c(1, 6:20, 30, 31, 32, 235)
  standard_values <- c(
    sum(as.numeric(age_stand$std_population[1:2])),
    as.numeric(age_stand$std_population[3:21])
  )
  weights <- data.table(age_id = standard_age_ids, weight = standard_values)
  weights <- weights[age_id %in% age_ids]
  weights[, age_order := match(age_id, age_ids)]
  setorder(weights, age_order)
  weights[, age_order := NULL]
  if (!identical(as.integer(weights$age_id), as.integer(age_ids))) {
    stop("Could not align standard weights to model age groups")
  }
  ans <- weights$weight / sum(weights$weight)
  ans[length(ans)] <- 1 - sum(ans[-length(ans)])
  ans
}

prepare_apc <- function(cause, measure) {
  d <- gbd[
    location_name == "China" & sex_name == "Both" &
      cause_name == cause & measure_name == measure &
      metric_name == "Number" & year %in% all_years &
      age_id %in% c(10:20, 30:32, 235),
    .(year, age_id, age_name, val)
  ]
  if (nrow(d) == 0L) stop("No data for ", cause, " / ", measure)

  age_lookup <- unique(d[, .(age_id, age_name)])
  setorder(age_lookup, age_id)
  age_ids <- age_lookup$age_id
  expected_n <- length(all_years) * length(age_ids)
  if (nrow(d) != expected_n || uniqueN(d$year) != length(all_years)) {
    stop("Incomplete age-year grid for ", cause, " / ", measure)
  }

  # Match the original implementation: round GBD estimates to integers before
  # fitting the Poisson model.
  d[, observed := round(val)]
  count_wide <- dcast(d, year ~ age_id, value.var = "observed")
  setorder(count_wide, year)
  if (!identical(count_wide$year, all_years)) stop("Year alignment failed")
  count_matrix <- as.data.frame(count_wide[, -"year"])
  colnames(count_matrix) <- age_lookup$age_name
  rownames(count_matrix) <- all_years

  p <- as.data.table(GBDpop1990_2100)[
    location_id == 6 & sex_name == "Both" & year %in% all_years &
      age_id %in% age_ids,
    .(year, age_id, val)
  ]
  if (nrow(p) != expected_n) {
    stop("Population age-year grid is incomplete for ", cause, " / ", measure)
  }
  pop_wide <- dcast(p, year ~ age_id, value.var = "val")
  setorder(pop_wide, year)
  if (!identical(pop_wide$year, all_years)) stop("Population year alignment failed")
  pop_matrix <- as.data.frame(pop_wide[, -"year"])
  colnames(pop_matrix) <- age_lookup$age_name
  rownames(pop_matrix) <- all_years

  list(
    apc = APCList(count_matrix, pop_matrix, gf = 5,
                  agelab = age_lookup$age_name),
    observed = d,
    age_lookup = age_lookup,
    standard_weights = make_standard_weights(age_ids)
  )
}

fit_and_extract <- function(cause, measure) {
  message("Fitting: ", cause, " / ", measure)
  x <- prepare_apc(cause, measure)
  fit <- BAPC(
    x$apc,
    predict = list(npredict = length(validation_years), retro = TRUE),
    verbose = FALSE,
    secondDiff = FALSE,
    model = model_spec,
    stdweight = x$standard_weights
  )

  projections <- agespec.proj(fit)
  pieces <- lapply(seq_along(projections), function(i) {
    m <- projections[[i]][as.character(validation_years), , drop = FALSE]
    data.table(
      year = validation_years,
      age_id = x$age_lookup$age_id[i],
      age_name = x$age_lookup$age_name[i],
      predicted_mean = as.numeric(m[, "mean"]),
      predicted_sd = as.numeric(m[, "sd"])
    )
  })
  ans <- rbindlist(pieces)
  ans <- merge(
    ans,
    x$observed[year %in% validation_years,
               .(year, age_id, observed_raw = val, observed)],
    by = c("year", "age_id"), all.x = TRUE, sort = FALSE
  )
  ans[, `:=`(
    cause_name = cause,
    measure_name = measure,
    lower_80 = pmax(0, predicted_mean - qnorm(0.90) * predicted_sd),
    upper_80 = predicted_mean + qnorm(0.90) * predicted_sd,
    lower_95 = pmax(0, predicted_mean - qnorm(0.975) * predicted_sd),
    upper_95 = predicted_mean + qnorm(0.975) * predicted_sd
  )]
  ans[, `:=`(
    error = predicted_mean - observed,
    absolute_error = abs(predicted_mean - observed),
    ape_percent = fifelse(observed > 0,
                          abs(predicted_mean - observed) / observed * 100,
                          NA_real_),
    covered_80 = observed >= lower_80 & observed <= upper_80,
    covered_95 = observed >= lower_95 & observed <= upper_95
  )]
  setcolorder(ans, c(
    "cause_name", "measure_name", "year", "age_id", "age_name",
    "observed_raw", "observed", "predicted_mean", "predicted_sd",
    "lower_80", "upper_80", "lower_95", "upper_95", "error",
    "absolute_error", "ape_percent", "covered_80", "covered_95"
  ))
  ans
}

predictions <- rbindlist(lapply(causes, function(cause) {
  rbindlist(lapply(measures, function(measure) fit_and_extract(cause, measure)))
}))

summary_table <- predictions[, .(
  held_out_cells = .N,
  zero_observed_cells = sum(observed == 0),
  MAE = mean(absolute_error),
  RMSE = sqrt(mean(error^2)),
  MAPE_percent = mean(ape_percent, na.rm = TRUE),
  WAPE_percent = sum(absolute_error) / sum(observed) * 100,
  aggregate_bias_percent = sum(error) / sum(observed) * 100,
  coverage_80_percent = mean(covered_80) * 100,
  coverage_95_percent = mean(covered_95) * 100
), by = .(cause_name, measure_name)]

overall_summary <- predictions[, .(
  held_out_cells = .N,
  zero_observed_cells = sum(observed == 0),
  MAE = mean(absolute_error),
  RMSE = sqrt(mean(error^2)),
  MAPE_percent = mean(ape_percent, na.rm = TRUE),
  WAPE_percent = sum(absolute_error) / sum(observed) * 100,
  aggregate_bias_percent = sum(error) / sum(observed) * 100,
  coverage_80_percent = mean(covered_80) * 100,
  coverage_95_percent = mean(covered_95) * 100
)]
overall_summary[, `:=`(cause_name = "Overall", measure_name = "Both measures")]
setcolorder(overall_summary, names(summary_table))
summary_table <- rbind(summary_table, overall_summary)

year_totals <- predictions[, .(
  observed = sum(observed),
  predicted_mean = sum(predicted_mean)
), by = .(cause_name, measure_name, year)]
year_totals[, error_percent := (predicted_mean - observed) / observed * 100]

fwrite(predictions, file.path(data_out_dir, "bapc_temporal_validation_predictions.csv"))
fwrite(summary_table, file.path(data_out_dir, "Table_BAPC_temporal_validation.csv"))
fwrite(year_totals, file.path(data_out_dir, "bapc_temporal_validation_year_totals.csv"))

measure_labels <- c(
  "Deaths" = "Deaths",
  "DALYs (Disability-Adjusted Life Years)" = "DALYs"
)
cause_labels <- c(
  "Cardiovascular diseases" = "Cardiovascular diseases",
  "Ischemic heart disease" = "Ischemic heart disease",
  "Stroke" = "Stroke",
  "Lower extremity peripheral arterial disease" = "LEPAD"
)
year_totals[, measure_plot := factor(measure_labels[measure_name],
                                     levels = c("Deaths", "DALYs"))]
year_totals[, cause_plot := factor(cause_labels[cause_name],
                                   levels = unname(cause_labels))]
plot_long <- melt(
  year_totals,
  id.vars = c("cause_plot", "measure_plot", "year"),
  measure.vars = c("observed", "predicted_mean"),
  variable.name = "series", value.name = "value"
)
plot_long[, series := factor(series,
                             levels = c("observed", "predicted_mean"),
                             labels = c("Observed", "BAPC prediction"))]

p <- ggplot(plot_long, aes(x = year, y = value, color = series,
                           linetype = series, group = series)) +
  geom_line(linewidth = 0.75) +
  geom_point(size = 1.8) +
  facet_grid(cause_plot ~ measure_plot, scales = "free_y") +
  scale_color_manual(values = c("Observed" = "#222222",
                                "BAPC prediction" = "#E64B35")) +
  scale_linetype_manual(values = c("Observed" = "solid",
                                   "BAPC prediction" = "dashed")) +
  scale_x_continuous(breaks = validation_years) +
  scale_y_continuous(labels = scales::label_number(big.mark = ",")) +
  labs(
    x = "Held-out year", y = "All-age total",
    color = NULL, linetype = NULL,
    title = "Temporal validation of BAPC forecasts (training period: 1990–2018)",
    subtitle = "Observed and predicted totals are sums over the modelled age groups"
  ) +
  theme_bw(base_size = 10) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "#F2F2F2"),
    plot.title = element_text(face = "bold")
  )

ggsave(file.path(figure_out_dir, "Figure_BAPC_temporal_validation.png"), p,
       width = 9.5, height = 9, dpi = 400, bg = "white")
ggsave(file.path(figure_out_dir, "Figure_BAPC_temporal_validation.pdf"), p,
       width = 9.5, height = 9, device = cairo_pdf)

specification <- data.table(
  item = c(
    "Likelihood", "Link and exposure", "Age effect", "Period effect",
    "Cohort effect", "Overdispersion", "Hyperprior interpretation",
    "APC grid factor", "Observed period", "Forecast period",
    "Temporal validation", "INLA settings", "Forecast uncertainty",
    "Population exposure", "Input rounding", "Missing age groups",
    "Software"
  ),
  implementation = c(
    "Poisson",
    "log link with age-year population/person-years supplied through INLA E",
    "second-order random walk (RW2); log-Gamma precision prior, param=c(1, 0.00005); initial log-precision=4; scale.model=FALSE",
    "first-order random walk (RW1); log-Gamma precision prior, param=c(1, 0.00005); initial log-precision=4; scale.model=FALSE",
    "second-order random walk (RW2); log-Gamma precision prior, param=c(1, 0.00005); initial log-precision=4; scale.model=FALSE",
    "independent and identically distributed (iid) random effect; log-Gamma precision prior, param=c(1, 0.005); initial log-precision=4",
    "BAPC passes param to INLA's loggamma prior for precision; in this parameterization precision is Gamma(shape, rate)",
    "gf=5 years",
    "1990-2023",
    "2024-2035 (12 years)",
    "2019-2023 masked and predicted after fitting 1990-2018; all other settings unchanged",
    "BAPC 0.0.36 calling INLA; strategy and integration method not explicitly set in code and therefore package defaults were used",
    "posterior predictive mean and SD; central 80% and 95% intervals calculated as mean +/- 1.2816 or 1.9600 SD and truncated at zero",
    "GBDpop1990_2100 object bundled with the Shiny application; China, Both sexes, matching age-year cells",
    "GBD point estimates rounded to integers before Poisson fitting",
    "Age groups absent from the cause-specific GBD extract were excluded, not filled with structural zeros",
    paste0("R ", getRversion(), "; BAPC ", packageVersion("BAPC"),
           "; INLA ", packageVersion("INLA"))
  )
)
fwrite(specification, file.path(data_out_dir, "Table_BAPC_model_specification.csv"))

writeLines(capture.output(sessionInfo()),
           file.path(software_out_dir, "BAPC_validation_sessionInfo.txt"))

message("Validation data written to: ", data_out_dir)
