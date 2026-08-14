#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

root <- normalizePath(".", winslash = "/", mustWork = TRUE)
input <- file.path(root, "data", "raw", "IHME-GBD_2023_DATA-f52a0ca2-1.csv")
out_fig <- file.path(root, "figures", "reproduced")
out_tab <- file.path(root, "tables")
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
d <- fread(input)

cause_order <- c(
  "Lower extremity peripheral arterial disease",
  "Stroke", "Ischemic heart disease", "Cardiovascular diseases"
)

plot_data <- rbindlist(list(
  d[year == 2023 & location_name == "China" & sex_name == "Both" &
      metric_name == "Number" & age_name == "All ages",
    .(measure_name, cause_name, statistic = "Number", value = val,
      lower, upper)],
  d[year == 2023 & location_name == "China" & sex_name == "Both" &
      metric_name == "Rate" & age_name == "Age-standardized",
    .(measure_name, cause_name, statistic = "Age-standardized rate",
      value = val, lower, upper)]
))
plot_data[, cause_name := factor(cause_name, levels = cause_order)]
setorder(plot_data, measure_name, statistic, cause_name)
fwrite(plot_data, file.path(out_tab, "Figure1_source_values.csv"))

make_panel <- function(measure_value, statistic_value, ylabel) {
  x <- plot_data[
    measure_name == measure_value & statistic == statistic_value
  ]
  ggplot(x, aes(cause_name, value)) +
    geom_col(fill = "#E64B35", width = 0.9) +
    geom_text(aes(label = sprintf("%.2f", value)), vjust = -0.25,
              size = 3.2, fontface = "bold") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(x = NULL, y = ylabel) +
    theme_classic(base_size = 11) +
    theme(
      axis.text.x = element_text(angle = 0, hjust = 0.5),
      axis.title.y = element_text(face = "bold"),
      plot.tag = element_text(size = 22, family = "serif")
    )
}

p1 <- make_panel("Deaths", "Number", "Deaths")
p2 <- make_panel("Deaths", "Age-standardized rate", "Rate (per 100,000)")
p3 <- make_panel("DALYs (Disability-Adjusted Life Years)", "Number", "DALYs")
p4 <- make_panel("DALYs (Disability-Adjusted Life Years)",
                 "Age-standardized rate", "Rate (per 100,000)")

p <- (p1 | p2) / (p3 | p4) +
  plot_annotation(tag_levels = "A")

ggsave(file.path(out_fig, "Figure1_reproduced.png"), p,
       width = 15, height = 7.2, dpi = 300, bg = "white")
ggsave(file.path(out_fig, "Figure1_reproduced.pdf"), p,
       width = 15, height = 7.2)
