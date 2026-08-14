#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(segmented)
})

root <- normalizePath(".", winslash = "/", mustWork = TRUE)
d <- fread(file.path(root, "data", "raw", "IHME-GBD_2023_DATA-f52a0ca2-1.csv"))
out_fig <- file.path(root, "figures", "reproduced")
out_tab <- file.path(root, "tables")
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)

select_series <- function(measure_value, statistic_value) {
  if (statistic_value == "Number") {
    d[location_name == "China" & sex_name == "Both" &
        cause_name == "Cardiovascular diseases" &
        measure_name == measure_value & metric_name == "Number" &
        age_name == "All ages", .(year, value = val)]
  } else {
    d[location_name == "China" & sex_name == "Both" &
        cause_name == "Cardiovascular diseases" &
        measure_name == measure_value & metric_name == "Rate" &
        age_name == "Age-standardized", .(year, value = val)]
  }
}

fit_joinpoint <- function(x, panel_name) {
  setorder(x, year)
  base <- glm(log(value) ~ year, data = x)
  fit <- selgmented(base, seg.Z = ~year, type = "bic", Kmax = 5)
  # Match the original Shiny function, which truncated estimated breakpoints
  # to integer calendar years rather than rounding them.
  breakpoints <- sort(as.integer(fit$psi[, "Est."]))
  bounds <- c(min(x$year), breakpoints, max(x$year))
  slope_matrix <- slope(fit)$year
  slopes <- as.numeric(slope_matrix[, 1])
  low <- as.numeric(slope_matrix[, 4])
  high <- as.numeric(slope_matrix[, 5])
  apc <- (exp(slopes) - 1) * 100
  apc_low <- (exp(low) - 1) * 100
  apc_high <- (exp(high) - 1) * 100
  lengths <- diff(bounds)
  aapc <- weighted.mean(apc, lengths)
  apc_table <- data.table(
    panel = panel_name,
    segment_start = bounds[-length(bounds)],
    segment_end = bounds[-1],
    APC_percent = apc,
    APC_lower_95 = apc_low,
    APC_upper_95 = apc_high,
    AAPC_percent = aapc
  )
  fitted_data <- data.table(
    panel = panel_name,
    year = x$year,
    observed = x$value,
    fitted = exp(fitted(fit))
  )
  list(fit = fit, breaks = breakpoints, apc = apc_table,
       fitted = fitted_data, aapc = aapc)
}

specs <- list(
  A = list("Deaths", "Number", "Deaths"),
  B = list("Deaths", "Rate", "ASMR per 100,000"),
  C = list("DALYs (Disability-Adjusted Life Years)", "Number", "DALYs"),
  D = list("DALYs (Disability-Adjusted Life Years)", "Rate", "ASDR per 100,000")
)

fits <- lapply(names(specs), function(panel) {
  z <- specs[[panel]]
  fit_joinpoint(select_series(z[[1]], z[[2]]), panel)
})
names(fits) <- names(specs)

fwrite(rbindlist(lapply(fits, `[[`, "apc")),
       file.path(out_tab, "Figure2_APC_AAPC_results.csv"))
fwrite(rbindlist(lapply(fits, `[[`, "fitted")),
       file.path(out_tab, "Figure2_observed_and_fitted.csv"))

make_panel <- function(panel) {
  fit <- fits[[panel]]
  z <- specs[[panel]]
  labels <- fit$apc[, sprintf(
    "%d-%d, APC=%.2f (%.2f, %.2f)%s",
    segment_start, segment_end, APC_percent, APC_lower_95,
    APC_upper_95,
    ifelse(APC_lower_95 > 0 | APC_upper_95 < 0, "*", "")
  )]
  annotation <- paste(c(labels, sprintf("AAPC=%.2f", fit$aapc)), collapse = "\n")
  ggplot(fit$fitted, aes(year, observed)) +
    geom_point(color = "#6C63FF", size = 1.2) +
    geom_line(aes(y = fitted), color = "red", linewidth = 0.6) +
    geom_vline(xintercept = c(1990, fit$breaks, 2023), linetype = "dashed") +
    annotate("text", x = 1990.3, y = Inf, label = annotation,
             hjust = 0, vjust = 1.3, size = 3.0, family = "serif") +
    scale_x_continuous(breaks = seq(1990, 2020, 5)) +
    labs(x = "Year", y = z[[3]], tag = panel) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      axis.title = element_text(face = "bold"),
      plot.tag = element_text(size = 22, family = "serif")
    )
}

p <- (make_panel("A") | make_panel("B")) /
  (make_panel("C") | make_panel("D"))
ggsave(file.path(out_fig, "Figure2_reproduced.png"), p,
       width = 14, height = 9, dpi = 300, bg = "white")
ggsave(file.path(out_fig, "Figure2_reproduced.pdf"), p,
       width = 14, height = 9)
