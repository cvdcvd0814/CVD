#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

root <- normalizePath(".", winslash = "/", mustWork = TRUE)
d <- fread(file.path(root, "data", "raw", "IHME-GBD_2023_DATA-f52a0ca2-1.csv"))
out_fig <- file.path(root, "figures", "reproduced")
out_tab <- file.path(root, "tables")
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)

age_ids <- c(10:20, 30:32, 235)
age_lookup <- unique(d[age_id %in% age_ids, .(age_id, age_name)])
setorder(age_lookup, age_id)
age_levels <- age_lookup$age_name
cause_levels <- c(
  "Cardiovascular diseases", "Ischemic heart disease",
  "Lower extremity peripheral arterial disease", "Stroke"
)
palette <- c(
  "Cardiovascular diseases" = "#E64B35",
  "Ischemic heart disease" = "#4DBBD5",
  "Lower extremity peripheral arterial disease" = "#00A087",
  "Stroke" = "#3C5488"
)

plot_data <- d[
  year == 2023 & location_name == "China" & sex_name %in% c("Male", "Female") &
    age_id %in% age_ids & cause_name %in% cause_levels,
  .(measure_name, metric_name, sex_name, age_id, age_name, cause_name,
    value = val, lower, upper)
]
plot_data[, signed_value := ifelse(sex_name == "Male", -value, value)]
plot_data[, age_name := factor(age_name, levels = age_levels)]
plot_data[, cause_name := factor(cause_name, levels = cause_levels)]
fwrite(plot_data, file.path(out_tab, "Figure3_source_values.csv"))

make_pyramid <- function(measure_value, metric_value, x_label, tag) {
  x <- plot_data[measure_name == measure_value & metric_name == metric_value]
  x_limit <- max(abs(x$signed_value))
  ggplot(x, aes(x = signed_value, y = age_name, fill = cause_name)) +
    geom_col(width = 0.9, colour = "black", linewidth = 0.25) +
    geom_vline(xintercept = 0, linewidth = 0.45) +
    annotate("text", x = -0.25 * x_limit, y = age_levels[length(age_levels)],
             label = "Male", vjust = 1.2, size = 4) +
    annotate("text", x = 0.25 * x_limit, y = age_levels[length(age_levels)],
             label = "Female", vjust = 1.2, size = 4) +
    scale_fill_manual(values = palette, name = "Cause") +
    scale_x_continuous(labels = function(z) comma(abs(z))) +
    labs(x = x_label, y = NULL, tag = tag) +
    theme_bw(base_size = 10.5) +
    theme(
      panel.grid.minor = element_blank(),
      axis.title.x = element_text(face = "bold"),
      plot.tag = element_text(size = 22, family = "serif"),
      legend.position = "right"
    )
}

pA <- make_pyramid("Deaths", "Number", "Deaths", "A")
pB <- make_pyramid("Deaths", "Rate", "Deaths per 100,000", "B")
pC <- make_pyramid("DALYs (Disability-Adjusted Life Years)", "Number",
                   "DALYs", "C")
pD <- make_pyramid("DALYs (Disability-Adjusted Life Years)", "Rate",
                   "DALYs per 100,000", "D")
p <- ((pA | pB) / (pC | pD)) + plot_layout(guides = "collect") &
  theme(legend.position = "right")

ggsave(file.path(out_fig, "Figure3_reproduced.png"), p,
       width = 15, height = 12, dpi = 300, bg = "white")
ggsave(file.path(out_fig, "Figure3_reproduced.pdf"), p,
       width = 15, height = 12)
