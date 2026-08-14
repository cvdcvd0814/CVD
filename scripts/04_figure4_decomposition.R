#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

root_dir <- normalizePath(".", winslash = "/", mustWork = TRUE)
input_csv <- file.path(root_dir, "data", "raw",
                       "IHME-GBD_2023_DATA-f52a0ca2-1.csv")
population_csv <- file.path(root_dir, "data", "auxiliary",
                            "population_gbd2023_china_both_1990_2023.csv")
data_output_dir <- file.path(root_dir, "data", "derived", "decomposition")
table_output_dir <- file.path(root_dir, "tables")
figure_output_dir <- file.path(root_dir, "figures", "reproduced")
dir.create(data_output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_output_dir, recursive = TRUE, showWarnings = FALSE)

gbd <- fread(input_csv)
population <- fread(population_csv)
setnames(population, "population", "val")

baseline_year <- 1990L
comparison_year <- 2023L
target_location <- "China"
target_sex <- "Both"

# Burden count under a specified combination of age composition (s), total
# population (N), and age-specific rate (r, reported per 100,000).
burden_count <- function(s, N, r) {
  sum(s * N * r / 100000)
}

# Three-factor Shapley decomposition. Each component is the average marginal
# contribution over all six possible orders in which the three factors can
# change from baseline to comparison year.
decompose_three_factor <- function(s0, s1, N0, N1, r0, r1) {
  permutations <- list(
    c("A", "P", "E"), c("A", "E", "P"),
    c("P", "A", "E"), c("P", "E", "A"),
    c("E", "A", "P"), c("E", "P", "A")
  )

  effects <- c(A = 0, P = 0, E = 0)

  evaluate_state <- function(state) {
    burden_count(
      if (state[["A"]]) s1 else s0,
      if (state[["P"]]) N1 else N0,
      if (state[["E"]]) r1 else r0
    )
  }

  for (ordering in permutations) {
    state <- c(A = FALSE, P = FALSE, E = FALSE)
    previous <- evaluate_state(state)
    for (component in ordering) {
      state[[component]] <- TRUE
      current <- evaluate_state(state)
      effects[[component]] <- effects[[component]] + current - previous
      previous <- current
    }
  }

  effects <- effects / length(permutations)
  names(effects) <- c("Aging", "Population", "Epidemiological_Change")
  effects
}

causes <- c(
  "Cardiovascular diseases",
  "Ischemic heart disease",
  "Stroke",
  "Lower extremity peripheral arterial disease"
)

measures <- c(
  "Deaths",
  "DALYs (Disability-Adjusted Life Years)"
)

calculate_one <- function(cause_value, measure_value) {
  selected <- gbd[
    location_name == target_location &
      sex_name == target_sex &
      cause_name == cause_value &
      measure_name == measure_value &
      metric_name == "Rate" &
      year %in% c(baseline_year, comparison_year) &
      !age_name %in% c("All ages", "Age-standardized")
  ]

  if (selected[, anyDuplicated(paste(year, age_id))] != 0L) {
    stop("Duplicate year-age records: ", cause_value, " / ", measure_value)
  }

  age_sets <- split(selected$age_id, selected$year)
  if (!setequal(age_sets[[as.character(baseline_year)]],
                age_sets[[as.character(comparison_year)]])) {
    stop("Age sets differ by year: ", cause_value, " / ", measure_value)
  }

  selected <- selected %>%
    arrange(year, age_id) %>%
    left_join(
      population %>%
        filter(
          location_name == target_location,
          sex_name == target_sex,
          year %in% c(baseline_year, comparison_year),
          age_id %in% unique(selected$age_id)
        ) %>%
        select(year, age_id, population = val),
      by = c("year", "age_id")
    )

  if (anyNA(selected$population)) {
    stop("Missing population record: ", cause_value, " / ", measure_value)
  }

  year0 <- selected %>% filter(year == baseline_year) %>% arrange(age_id)
  year1 <- selected %>% filter(year == comparison_year) %>% arrange(age_id)

  N0 <- sum(year0$population)
  N1 <- sum(year1$population)
  s0 <- year0$population / N0
  s1 <- year1$population / N1
  r0 <- year0$val
  r1 <- year1$val

  effects <- decompose_three_factor(s0, s1, N0, N1, r0, r1)
  count0 <- burden_count(s0, N0, r0)
  count1 <- burden_count(s1, N1, r1)
  overall_change <- count1 - count0
  residual <- sum(effects) - overall_change

  tibble(
    location = target_location,
    sex = target_sex,
    cause = cause_value,
    measure = measure_value,
    baseline_year = baseline_year,
    comparison_year = comparison_year,
    baseline_count_reconstructed = count0,
    comparison_count_reconstructed = count1,
    overall_difference = overall_change,
    aging = unname(effects[["Aging"]]),
    population = unname(effects[["Population"]]),
    epidemiological_change = unname(effects[["Epidemiological_Change"]]),
    aging_percentage = unname(effects[["Aging"]] / overall_change * 100),
    population_percentage = unname(effects[["Population"]] / overall_change * 100),
    epidemiological_change_percentage = unname(effects[["Epidemiological_Change"]] / overall_change * 100),
    component_sum = sum(effects),
    additivity_residual = residual,
    number_of_age_groups = nrow(year0),
    age_range = paste0(first(year0$age_name), " to ", last(year0$age_name))
  )
}

results <- bind_rows(lapply(causes, function(cause_value) {
  bind_rows(lapply(measures, function(measure_value) {
    calculate_one(cause_value, measure_value)
  }))
}))

results <- results %>%
  mutate(
    cause = factor(cause, levels = causes),
    measure = factor(measure, levels = measures)
  ) %>%
  arrange(cause, measure) %>%
  mutate(across(where(is.factor), as.character))

fwrite(
  results,
  file.path(data_output_dir, "decomposition_recalculated.csv")
)

table_long <- results %>%
  transmute(
    Cause = cause,
    Measure = if_else(measure == "Deaths", "Deaths", "DALYs"),
    `Overall difference` = overall_difference,
    `Aging, n (%)` = sprintf("%.2f (%.2f%%)", aging, aging_percentage),
    `Population growth, n (%)` = sprintf("%.2f (%.2f%%)", population, population_percentage),
    `Epidemiological change, n (%)` = sprintf(
      "%.2f (%.2f%%)",
      epidemiological_change,
      epidemiological_change_percentage
    ),
    `Component sum` = component_sum,
    `Additivity residual` = additivity_residual
  )

fwrite(
  table_long,
  file.path(table_output_dir, "Table_decomposition_recalculated.csv")
)

plot_data <- results %>%
  select(cause, measure, overall_difference, aging, population, epidemiological_change) %>%
  pivot_longer(
    cols = c(aging, population, epidemiological_change),
    names_to = "component",
    values_to = "contribution"
  ) %>%
  mutate(
    component = recode(
      component,
      aging = "Aging",
      population = "Population growth",
      epidemiological_change = "Epidemiological change"
    ),
    component = factor(
      component,
      levels = c("Aging", "Population growth", "Epidemiological change")
    )
  )

palette <- c(
  "Aging" = "#E64B35",
  "Population growth" = "#00A087",
  "Epidemiological change" = "#4DBBD5"
)

panel_letters <- c("A", "a", "B", "b", "C", "c", "D", "d")
plots <- vector("list", length = nrow(results))

for (i in seq_len(nrow(results))) {
  current <- results[i, ]
  panel_data <- plot_data %>%
    filter(cause == current$cause, measure == current$measure)

  x_title <- if (current$measure == "Deaths") "Change in deaths" else "Change in DALYs"

  plots[[i]] <- ggplot(
    panel_data,
    aes(x = "Both", y = contribution, fill = component)
  ) +
    geom_col(width = 0.62, position = "stack") +
    annotate(
      "point",
      x = "Both",
      y = current$overall_difference,
      colour = "black",
      size = 2.6
    ) +
    coord_flip() +
    scale_fill_manual(values = palette, drop = FALSE) +
    scale_y_continuous(labels = label_number(big.mark = ","), expand = expansion(mult = c(0.08, 0.08))) +
    labs(
      title = current$cause,
      subtitle = "Both sexes, China, 1990-2023",
      x = NULL,
      y = x_title,
      fill = NULL,
      tag = panel_letters[[i]]
    ) +
    theme_bw(base_size = 10.5) +
    theme(
      plot.title = element_text(size = 10.5, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 8.5, hjust = 0.5),
      plot.tag = element_text(size = 18, face = "bold"),
      axis.title.x = element_text(size = 9.5),
      axis.text.x = element_text(size = 8.5, angle = 35, hjust = 1),
      axis.text.y = element_text(size = 9),
      panel.grid.minor = element_blank(),
      legend.position = "top"
    )
}

figure <- wrap_plots(plots, ncol = 2, guides = "collect") +
  plot_annotation(
    theme = theme(
      legend.position = "top"
    )
  ) & theme(legend.position = "top")

ggsave(
  file.path(figure_output_dir, "Figure4_reproduced.png"),
  figure,
  width = 14,
  height = 10,
  dpi = 320,
  bg = "white"
)

ggsave(
  file.path(figure_output_dir, "Figure4_reproduced.pdf"),
  figure,
  width = 14,
  height = 10,
  device = cairo_pdf,
  bg = "white"
)

cat("Wrote corrected decomposition data to:", data_output_dir, "\n")
cat("Wrote corrected decomposition figure to:", figure_output_dir, "\n")
cat("Maximum absolute additivity residual:", max(abs(results$additivity_residual)), "\n")
