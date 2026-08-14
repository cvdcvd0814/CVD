#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(BAPC)
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

set.seed(20240815)
root <- normalizePath(".", winslash = "/", mustWork = TRUE)
gbd <- fread(file.path(root, "data", "raw",
                       "IHME-GBD_2023_DATA-f52a0ca2-1.csv"))
population <- fread(file.path(root, "data", "auxiliary",
                              "population_forecast_china_both_1990_2035.csv"))
age_standard <- fread(file.path(root, "data", "auxiliary",
                                "age_standard_weights_source.csv"))
out_data <- file.path(root, "data", "derived", "bapc_forecasts")
out_fig <- file.path(root, "figures", "reproduced")
dir.create(out_data, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)

causes <- c(
  "Cardiovascular diseases",
  "Ischemic heart disease",
  "Stroke",
  "Lower extremity peripheral arterial disease"
)
measures <- c("Deaths", "DALYs (Disability-Adjusted Life Years)")
observed_years <- 1990:2023
all_years <- 1990:2035
forecast_years <- 2024:2035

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

standard_weights <- function(age_ids) {
  standard_age_ids <- c(1, 6:20, 30, 31, 32, 235)
  values <- c(sum(age_standard$std_population[1:2]),
              age_standard$std_population[3:21])
  w <- data.table(age_id = standard_age_ids, weight = values)
  w <- w[match(age_ids, age_id)]
  if (anyNA(w$weight)) stop("Missing standard weight")
  ans <- w$weight / sum(w$weight)
  # Make the sum exactly one to avoid BAPC's exact floating-point comparison.
  ans[length(ans)] <- 1 - sum(ans[-length(ans)])
  ans
}

prepare_model <- function(cause_value, measure_value) {
  d <- gbd[
    location_name == "China" & sex_name == "Both" &
      cause_name == cause_value & measure_name == measure_value &
      metric_name == "Number" & year %in% observed_years &
      age_id %in% c(10:20, 30:32, 235),
    .(year, age_id, age_name, observed_raw = val)
  ]
  age_lookup <- unique(d[, .(age_id, age_name)])
  setorder(age_lookup, age_id)
  age_ids <- age_lookup$age_id
  d[, observed := round(observed_raw)]

  counts <- dcast(d, year ~ age_id, value.var = "observed")
  future <- data.table(year = forecast_years)
  for (id in age_ids) future[, (as.character(id)) := NA_real_]
  counts <- rbind(counts, future, fill = TRUE)
  setorder(counts, year)
  counts <- counts[, c("year", as.character(age_ids)), with = FALSE]
  count_matrix <- as.data.frame(counts[, -"year"])
  colnames(count_matrix) <- age_lookup$age_name
  rownames(count_matrix) <- all_years

  p <- population[age_id %in% age_ids & year %in% all_years,
                  .(year, age_id, population)]
  if (nrow(p) != length(all_years) * length(age_ids)) {
    stop("Incomplete population grid: ", cause_value, " / ", measure_value)
  }
  pwide <- dcast(p, year ~ age_id, value.var = "population")
  setorder(pwide, year)
  pwide <- pwide[, c("year", as.character(age_ids)), with = FALSE]
  pop_matrix <- as.data.frame(pwide[, -"year"])
  colnames(pop_matrix) <- age_lookup$age_name
  rownames(pop_matrix) <- all_years

  list(
    apc = APCList(count_matrix, pop_matrix, gf = 5,
                  agelab = age_lookup$age_name),
    age_lookup = age_lookup,
    observed = d,
    weights = standard_weights(age_ids)
  )
}

fit_one <- function(cause_value, measure_value) {
  message("Fitting final forecast: ", cause_value, " / ", measure_value)
  x <- prepare_model(cause_value, measure_value)
  fit <- BAPC(
    x$apc,
    predict = list(npredict = length(forecast_years), retro = TRUE),
    model = model_spec,
    secondDiff = FALSE,
    stdweight = x$weights,
    verbose = FALSE
  )
  projections <- agespec.proj(fit)
  pieces <- lapply(seq_along(projections), function(i) {
    m <- projections[[i]]
    data.table(
      cause_name = cause_value,
      measure_name = measure_value,
      year = all_years,
      age_id = x$age_lookup$age_id[i],
      age_name = x$age_lookup$age_name[i],
      predicted_mean = m[, "mean"],
      predicted_sd = m[, "sd"]
    )
  })
  ans <- rbindlist(pieces)
  ans[, `:=`(
    lower_95 = pmax(0, predicted_mean - qnorm(0.975) * predicted_sd),
    upper_95 = predicted_mean + qnorm(0.975) * predicted_sd,
    period = ifelse(year <= 2023, "Observed/fitted", "Forecast")
  )]
  ans <- merge(ans, x$observed[, .(year, age_id, observed_raw, observed)],
               by = c("year", "age_id"), all.x = TRUE, sort = FALSE)
  ans
}

forecast_data <- rbindlist(lapply(causes, function(cause_value) {
  rbindlist(lapply(measures, function(measure_value) {
    fit_one(cause_value, measure_value)
  }))
}))
setorder(forecast_data, cause_name, measure_name, age_id, year)
fwrite(forecast_data, file.path(out_data, "bapc_age_specific_forecasts.csv"))

totals <- forecast_data[, .(
  observed_total = if (all(is.na(observed))) NA_real_ else sum(observed, na.rm = TRUE),
  predicted_total_mean = sum(predicted_mean)
), by = .(cause_name, measure_name, year, period)]
fwrite(totals, file.path(out_data, "bapc_all_age_point_forecasts.csv"))

cause_file <- c(
  "Cardiovascular diseases" = "Figure5_CVD",
  "Ischemic heart disease" = "eFigure4_IHD",
  "Stroke" = "eFigure5_Stroke",
  "Lower extremity peripheral arterial disease" = "eFigure7_LEPAD"
)

make_measure_plot <- function(cause_value, measure_value, panel_tag) {
  x <- forecast_data[cause_name == cause_value & measure_name == measure_value]
  age_levels <- unique(x[order(age_id), age_name])
  x[, age_name := factor(age_name, levels = age_levels)]
  ggplot(x, aes(year, predicted_mean)) +
    geom_ribbon(data = x[year >= 2024],
                aes(ymin = lower_95, ymax = upper_95),
                fill = "#E64B35", alpha = 0.18) +
    geom_line(data = x[year <= 2023], color = "#4DBBD5", linewidth = 0.5) +
    geom_point(data = x[year <= 2023], color = "#4DBBD5", size = 0.8) +
    geom_line(data = x[year >= 2024], color = "#E64B35", linewidth = 0.55) +
    geom_point(data = x[year >= 2024], color = "#E64B35", size = 0.8) +
    geom_vline(xintercept = 2023, linetype = "dashed", color = "grey50") +
    facet_wrap(~age_name, ncol = 4, scales = "free_y") +
    scale_x_continuous(breaks = seq(1990, 2035, 10)) +
    scale_y_continuous(labels = label_number(big.mark = ",")) +
    labs(
      title = paste(cause_value, "-",
                    ifelse(measure_value == "Deaths", "Deaths", "DALYs")),
      x = "Year", y = "Posterior predictive count", tag = panel_tag
    ) +
    theme_bw(base_size = 8.5) +
    theme(
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold", hjust = 0.5),
      plot.tag = element_text(size = 20, family = "serif")
    )
}

for (cause_value in causes) {
  p <- make_measure_plot(cause_value, "Deaths", "A") /
    make_measure_plot(cause_value,
                      "DALYs (Disability-Adjusted Life Years)", "B")
  prefix <- unname(cause_file[cause_value])
  ggsave(file.path(out_fig, paste0(prefix, "_BAPC_reproduced.png")), p,
         width = 12, height = 15, dpi = 300, bg = "white")
  ggsave(file.path(out_fig, paste0(prefix, "_BAPC_reproduced.pdf")), p,
         width = 12, height = 15)
}

# eFigure 6 was an all-age LEPAD display. This corrected version plots crude
# totals as sums of age-specific posterior means. No interval is shown because
# a valid total interval requires the joint posterior, not summed marginals.
lepad <- totals[cause_name == "Lower extremity peripheral arterial disease"]
lepad[, outcome := ifelse(measure_name == "Deaths", "Deaths", "DALYs")]
p_total <- ggplot(lepad, aes(year, predicted_total_mean, color = period)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.2) +
  facet_wrap(~outcome, ncol = 1, scales = "free_y") +
  scale_color_manual(values = c("Observed/fitted" = "#4DBBD5",
                                "Forecast" = "#E64B35")) +
  scale_y_continuous(labels = label_number(big.mark = ",")) +
  labs(x = "Year", y = "Crude total (sum of modelled age groups)", color = NULL) +
  theme_bw(base_size = 10) +
  theme(legend.position = "top", panel.grid.minor = element_blank())
ggsave(file.path(out_fig, "eFigure6_LEPAD_all_age_reproduced.png"), p_total,
       width = 8, height = 7, dpi = 300, bg = "white")
