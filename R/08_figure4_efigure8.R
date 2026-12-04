#!/usr/bin/env Rscript
# Figure 4: four-factor decomposition of the 1990-2023 change in attributable ASCVD deaths and DALYs
#   (panels A-F: ASCVD by country; G-H: by vascular bed), absolute contributions with Monte Carlo 95% UIs.
# eFigure 8: factorization sensitivity (risk-deleted rate x PAF/(1-PAF) vs all-etiology rate x PAF) and
#   sub-period decomposition (1990-2019 vs 2019-2023).

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(scales)
})
source(file.path(getOption('lpa.repo_root', '.'), 'R', '00_config.R'))

save_pub_fig <- function(p, stem, w, h) {
  ggsave(file.path(fig_dir, paste0(stem, '.pdf')), p, width = w, height = h, dpi = 300)
  ggsave(file.path(fig_dir, paste0(stem, '.png')), p, width = w, height = h, dpi = 300, bg = 'white')
  ggsave(file.path(fig_dir, paste0(stem, '.tif')), p, width = w, height = h, dpi = 300, compression = 'lzw', bg = 'white')
  cat('Saved:', stem, '\n')
}

dec_df <- read_table('decomposition_4factor_1990_2023.csv')
sens_df <- read_table('decomposition_4factor_sensitivities.csv')
per_df <- read_table('decomposition_4factor_periods_1990_2019_2023.csv')

factor_cols <- c(
  'Population growth' = '#3E74A6',
  'Population aging' = '#E8A631',
  'Risk-deleted rate' = '#1E7E2C',
  'Physical activity exposure (PAF)' = '#A9327A'
)
fac_levels_y <- c(
  'Physical activity exposure (PAF)',
  'Risk-deleted rate',
  'Population aging',
  'Population growth'
)
fac_levels_leg <- rev(fac_levels_y)

fmt_signed <- function(x) {
  rx <- round(x)
  ifelse(rx >= 0, paste0('+', comma(rx)), paste0('-', comma(abs(rx))))
}

# Absolute contributions with Monte Carlo 95% UIs (error bars); one panel per country (A-F) and per
# country x vascular bed (G-H).
dec_long <- function(r) {
  data.frame(
    factor = factor(fac_levels_leg, levels = fac_levels_y),
    val = c(r$pop_growth, r$aging, r$base_rate_change, r$paf_change),
    lo  = c(r$N_lo, r$s_lo, r$r_lo, r$p_lo),
    hi  = c(r$N_hi, r$s_hi, r$r_hi, r$p_hi)
  )
}

draw_4bar <- function(df_b, ttl, xlab, show_y = TRUE, lbl_size = 3.1, title_size = 10.5) {
  df_b$lbl <- fmt_signed(df_b$val)
  span <- max(abs(c(df_b$lo, df_b$hi, df_b$val)), na.rm = TRUE)
  off <- span * 0.03
  df_b$lbl_x <- ifelse(df_b$val >= 0, pmax(df_b$hi, df_b$val) + off, pmin(df_b$lo, df_b$val) - off)
  df_b$hj <- ifelse(df_b$val >= 0, 0, 1)
  xmin_lim <- min(c(df_b$lo, df_b$val, 0)) - span * 0.38
  xmax_lim <- max(c(df_b$hi, df_b$val, 0)) + span * 0.38
  ggplot(df_b, aes(x = val, y = factor, fill = factor)) +
    geom_vline(xintercept = 0, colour = 'grey15', linewidth = 0.45) +
    geom_col(width = 0.56, show.legend = FALSE) +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.22, linewidth = 0.4, colour = 'grey20') +
    geom_text(aes(x = lbl_x, label = lbl, hjust = hj), size = lbl_size, colour = 'grey10') +
    scale_fill_manual(values = factor_cols) +
    scale_x_continuous(labels = comma, limits = c(xmin_lim, xmax_lim), breaks = pretty_breaks(4)) +
    labs(title = ttl, x = xlab, y = NULL) +
    theme_classic(base_size = 10.5) +
    theme(
      plot.title = element_text(face = 'bold', size = title_size, lineheight = 1.12),
      panel.grid.major.x = element_line(colour = 'grey88', linetype = 'dashed', linewidth = 0.35),
      axis.text.y = if (show_y) element_text(colour = 'grey10', size = 9.5) else element_blank(),
      axis.text.x = element_text(colour = 'grey15', size = 8.2)
    )
}

make_4bar_panel <- function(loc_id_val, loc_lbl, mid_val, tag_lbl, show_y = TRUE) {
  r <- subset(dec_df, location_id == loc_id_val & sex_id == 3 & cause_id == 491 & measure_id == mid_val)[1, ]
  meas_lbl <- ifelse(mid_val == 1, 'deaths', 'DALYs')
  ttl <- sprintf('%s  %s: ASCVD %s\nNet = %s (95%% UI %s to %s)', tag_lbl, loc_lbl, meas_lbl,
                 fmt_signed(r$net_change), comma(round(r$diff_lo)), comma(round(r$diff_hi)))
  draw_4bar(dec_long(r), ttl, sprintf('Change in attributable %s, 1990-2023', meas_lbl), show_y)
}

p4a <- make_4bar_panel(6,  'China',             1, 'A', show_y = TRUE)
p4b <- make_4bar_panel(67, 'Japan',             1, 'B', show_y = FALSE)
p4c <- make_4bar_panel(68, 'Republic of Korea', 1, 'C', show_y = FALSE)
p4d <- make_4bar_panel(6,  'China',             2, 'D', show_y = TRUE)
p4e <- make_4bar_panel(67, 'Japan',             2, 'E', show_y = FALSE)
p4f <- make_4bar_panel(68, 'Republic of Korea', 2, 'F', show_y = FALSE)

sub_lbls <- c('493' = 'IHD', '495' = 'Ischemic stroke', '502' = 'PAD')
make_subtype_grid <- function(mid_val, tag_lbl) {
  meas_lbl <- ifelse(mid_val == 1, 'deaths', 'DALYs')
  pl <- list()
  for (cid in c(493, 495, 502)) for (loc in c(6, 67, 68)) {
    r <- subset(dec_df, location_id == loc & sex_id == 3 & cause_id == cid & measure_id == mid_val)[1, ]
    ln <- c('6' = 'China', '67' = 'Japan', '68' = 'Republic of Korea')[as.character(loc)]
    ttl <- sprintf('%s, %s: net %s', sub_lbls[as.character(cid)], ln, fmt_signed(r$net_change))
    pl[[length(pl) + 1]] <- draw_4bar(dec_long(r), ttl, NULL, show_y = (loc == 6), lbl_size = 2.5, title_size = 9)
  }
  wrap_elements(wrap_plots(pl, ncol = 3, byrow = TRUE) +
    plot_annotation(title = sprintf('%s  Vascular-bed decomposition of attributable %s, 1990-2023 (absolute contributions, 95%% UI)', tag_lbl, meas_lbl),
                    theme = theme(plot.title = element_text(face = 'bold', size = 10.8))))
}

p4g <- make_subtype_grid(1, 'G')
p4h <- make_subtype_grid(2, 'H')

fig4 <- (wrap_elements((p4a | p4b | p4c) / (p4d | p4e | p4f))) / p4g / p4h +
  plot_layout(heights = c(1.15, 1.45, 1.45))
save_pub_fig(fig4, 'Figure 4', 15, 19)

# ==============================================================================
# eFigure 8: factorization sensitivity (risk-deleted vs all-etiology)
#            + Pre-pandemic (1990-2019) vs Pandemic-spanning (2019-2023) Sub-period Decomposition
# ==============================================================================
main_491 <- subset(dec_df, location_id %in% c(6, 67, 68) & sex_id == 3 & cause_id == 491)
sens_ae  <- subset(sens_df, location_id %in% c(6, 67, 68) & cause_id == 491 & sensitivity == 'all_etiology_m_PAF')

mk_sens_panel <- function(loc_id_val, loc_lbl, mid_val, tag_lbl, show_y = TRUE) {
  rm <- subset(main_491, location_id == loc_id_val & measure_id == mid_val)[1, ]
  rs <- subset(sens_ae,  location_id == loc_id_val & measure_id == mid_val)[1, ]
  fac_s <- c('Physical activity exposure (PAF)', 'Cause-specific rate', 'Population aging', 'Population growth')
  df_s <- rbind(
    data.frame(factor = factor(rev(fac_s), fac_s),
               spec = 'Risk-deleted rate x PAF/(1-PAF) (main)',
               val = c(rm$pop_growth, rm$aging, rm$base_rate_change, rm$paf_change)),
    data.frame(factor = factor(rev(fac_s), fac_s),
               spec = 'All-etiology rate x PAF (sensitivity)',
               val = c(rs$pop_growth, rs$aging, rs$base_rate_change, rs$paf_change))
  )
  df_s$spec <- factor(df_s$spec, c('All-etiology rate x PAF (sensitivity)',
                                   'Risk-deleted rate x PAF/(1-PAF) (main)'))
  meas_lbl <- ifelse(mid_val == 1, 'deaths', 'DALYs')
  ggplot(df_s, aes(x = val, y = factor, fill = spec)) +
    geom_vline(xintercept = 0, colour = 'grey15', linewidth = 0.45) +
    geom_col(position = position_dodge(width = 0.68), width = 0.62) +
    scale_fill_manual(
      values = c('Risk-deleted rate x PAF/(1-PAF) (main)' = '#3E74A6',
                 'All-etiology rate x PAF (sensitivity)' = '#BDBDBD'),
      breaks = c('Risk-deleted rate x PAF/(1-PAF) (main)',
                 'All-etiology rate x PAF (sensitivity)'),
      name = NULL
    ) +
    scale_x_continuous(labels = comma, expand = expansion(mult = 0.12)) +
    labs(title = sprintf('%s  %s: ASCVD %s', tag_lbl, loc_lbl, meas_lbl),
         x = sprintf('Contribution, 1990-2023 (%s)', meas_lbl), y = NULL) +
    theme_classic(base_size = 10) +
    theme(
      plot.title = element_text(face = 'bold', size = 10.2),
      panel.grid.major.x = element_line(colour = 'grey88', linetype = 'dashed', linewidth = 0.35),
      axis.text.y = if (show_y) element_text(colour = 'grey10', size = 9.8) else element_blank()
    )
}

pe8a <- mk_sens_panel(6,  'China',             1, 'A', TRUE)
pe8b <- mk_sens_panel(67, 'Japan',             1, 'B', FALSE)
pe8c <- mk_sens_panel(68, 'Republic of Korea', 1, 'C', FALSE)
pe8d <- mk_sens_panel(6,  'China',             2, 'D', TRUE)
pe8e <- mk_sens_panel(67, 'Japan',             2, 'E', FALSE)
pe8f <- mk_sens_panel(68, 'Republic of Korea', 2, 'F', FALSE)

# Sub-period comparison (1990-2019 vs 2019-2023, expressed as % of period-start burden)
per_491 <- subset(per_df, cause_id == 491)
per_491$period <- paste0(per_491$year_start, '-', per_491$year_end)
per_491$loc_per <- factor(
  paste0(per_491$location_name, ' (', per_491$period, ')'),
  rev(c('China (1990-2019)', 'China (2019-2023)',
        'Japan (1990-2019)', 'Japan (2019-2023)',
        'Republic of Korea (1990-2019)', 'Republic of Korea (2019-2023)'))
)
per_491$net_pct <- 100 * per_491$net_change / per_491$num_1990

mk_period_panel <- function(mid_val, tag_lbl) {
  zp <- subset(per_491, measure_id == mid_val)
  dl <- rbind(
    data.frame(zp[, c('loc_per'), drop = FALSE], factor = 'Population growth', val = 100 * zp$pop_growth / zp$num_1990),
    data.frame(zp[, c('loc_per'), drop = FALSE], factor = 'Population aging', val = 100 * zp$aging / zp$num_1990),
    data.frame(zp[, c('loc_per'), drop = FALSE], factor = 'Risk-deleted rate', val = 100 * zp$base_rate_change / zp$num_1990),
    data.frame(zp[, c('loc_per'), drop = FALSE], factor = 'Physical activity exposure (PAF)', val = 100 * zp$paf_change / zp$num_1990)
  )
  dl$factor <- factor(dl$factor, fac_levels_leg)
  meas_lbl <- ifelse(mid_val == 1, 'deaths', 'DALYs')
  ggplot(dl, aes(x = val, y = loc_per, fill = factor)) +
    geom_col(width = 0.62) +
    geom_vline(xintercept = 0, colour = 'grey15', linewidth = 0.45) +
    geom_point(data = zp, aes(x = net_pct, y = loc_per, shape = 'Net change'),
               inherit.aes = FALSE, size = 2.6, colour = 'black') +
    scale_fill_manual(values = factor_cols, name = NULL) +
    scale_shape_manual(values = c('Net change' = 18), name = NULL) +
    scale_x_continuous(labels = function(x) paste0(comma(x), '%'), expand = expansion(mult = 0.08)) +
    labs(title = sprintf('%s  Pre-pandemic (1990-2019) vs pandemic-era (2019-2023) %s', tag_lbl, meas_lbl),
         x = 'Contribution relative to period-start burden (%)', y = NULL) +
    theme_classic(base_size = 10) +
    theme(plot.title = element_text(face = 'bold', size = 10.2),
          panel.grid.major.x = element_line(colour = 'grey88', linetype = 'dashed', linewidth = 0.35))
}

pe8g <- mk_period_panel(1, 'G')
pe8h <- mk_period_panel(2, 'H')

top_sens <- ((pe8a | pe8b | pe8c) / (pe8d | pe8e | pe8f)) + plot_layout(guides = 'collect') &
  theme(legend.position = 'bottom')
bot_per  <- (pe8g | pe8h) + plot_layout(guides = 'collect') &
  theme(legend.position = 'bottom')

efig8 <- wrap_elements(top_sens) / wrap_elements(bot_per) + plot_layout(heights = c(1.65, 1.0))
save_pub_fig(efig8, 'eFigure 8', 13.8, 12.2)
cat('Figure 4 and eFigure 8 done.\n')
