#!/usr/bin/env Rscript
# Figures 1-3 and 5, and eFigures 1-7. Figure 4 and eFigure 8 are drawn by 08_figure4_efigure8.R.
# Each figure is saved as PDF, PNG (300 dpi) and LZW-compressed TIFF (300 dpi) in output/figures.

suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
  library(gridExtra)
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

country_cols <- c('China' = '#E64B35', 'Japan' = '#3C5488', 'Republic of Korea' = '#00A087',
                  'Global' = 'grey45', 'East Asia' = '#F39B7F', 'High-income Asia Pacific' = '#8491B4')
loc_levels <- c('China', 'Japan', 'Republic of Korea')

asr_df <- read_table('LPA_ASR_PAF_1990_2023_all_locations.csv')
sev_df <- read_table('SEV_summary_1990_2023.csv')
tot_df <- read_table('Total_vs_Attributable_3ASCVD_1990_2023.csv')
dec_df <- read_table('decomposition_4factor_1990_2023.csv')
jp_fit <- read_table('joinpoint_fitted.csv')
jp_seg <- read_table('joinpoint_segments.csv')
jp_aapc <- read_table('joinpoint_aapc.csv')
bapc_asr <- read_table('BAPC_ASR_and_totals_1990_2035.csv')
bapc_age <- read_table('BAPC_agespecific_1990_2035.csv')
val_age  <- read_table('BAPC_validation_agespecific.csv')
lpa_raw  <- read_input('lpa')
w_df     <- read_table('gbd2023_standard_weights_25plus.csv')

theme_iscience <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(face = 'bold', size = base_size),
      plot.title = element_text(face = 'bold', size = base_size + 1),
      legend.background = element_blank()
    )
}

# ==============================================================================
# Figure 1: 2023 exposure (SEV), PAFs, counts and age-standardized rates, with regional benchmarks
# ==============================================================================
sev_9023 <- subset(sev_df, location_id %in% c(6, 67, 68, 1, 5, 65) & sex_id == 3 & year %in% c(1990, 2023))
sev_9023$location_name <- factor(sev_9023$location_name,
                                 c('China', 'Japan', 'Republic of Korea', 'East Asia', 'High-income Asia Pacific', 'Global'))
sev_9023$year_f <- factor(sev_9023$year)

p1a <- ggplot(sev_9023, aes(x = location_name, y = sev_asr25, fill = year_f)) +
  geom_col(position = position_dodge(0.75), width = 0.68) +
  geom_errorbar(aes(ymin = sev_asr25_lo, ymax = sev_asr25_hi),
                position = position_dodge(0.75), width = 0.22, linewidth = 0.4) +
  scale_fill_manual(values = c('1990' = '#91D1C2', '2023' = '#3C5488'), name = 'Year') +
  labs(x = NULL, y = 'Age-standardized SEV (%, 25+)', title = 'A  Low physical activity exposure (SEV)') +
  theme_iscience(10.5) +
  theme(axis.text.x = element_text(angle = 28, hjust = 1), legend.position = c(0.84, 0.84))

paf_23 <- subset(asr_df, location_id %in% c(6, 67, 68) & sex_id == 3 & year == 2023 &
                 cause_id %in% c(493, 495, 502) & measure_id == 1)
paf_23$location_name <- factor(paf_23$location_name, loc_levels)
paf_23$subtype <- factor(paf_23$cause_id, c(493, 495, 502), c('IHD', 'Ischemic stroke', 'Lower extremity PAD'))

p1b <- ggplot(paf_23, aes(x = location_name, y = 100 * val_paf_asr, fill = subtype)) +
  geom_hline(yintercept = 0, linetype = 'dotted', colour = 'grey50') +
  geom_col(position = position_dodge(0.75), width = 0.68) +
  geom_errorbar(aes(ymin = 100 * lower_paf_asr, ymax = 100 * upper_paf_asr),
                position = position_dodge(0.75), width = 0.22, linewidth = 0.4) +
  scale_fill_manual(values = c('IHD' = '#E64B35', 'Ischemic stroke' = '#4DBBD5', 'Lower extremity PAD' = '#00A087'), name = NULL) +
  labs(x = NULL, y = 'Age-standardized death PAF (%)', title = 'B  Subtype PAFs in 2023 (with 95% UI)') +
  theme_iscience(10.5) +
  theme(legend.position = 'top')

d23_core <- subset(asr_df, location_id %in% c(6, 67, 68, 1, 5, 65) & sex_id == 3 & year == 2023 & cause_id == 491)
d23_3 <- subset(d23_core, location_id %in% c(6, 67, 68))
d23_3$location_name <- factor(d23_3$location_name, loc_levels)

p1c <- ggplot(subset(d23_3, measure_id == 1), aes(x = location_name, y = val_num25, fill = location_name)) +
  geom_col(width = 0.6, show.legend = FALSE) +
  geom_errorbar(aes(ymin = lower_num25, ymax = upper_num25), width = 0.18, linewidth = 0.45) +
  scale_fill_manual(values = country_cols) +
  scale_y_continuous(labels = comma) +
  labs(x = NULL, y = 'Attributable deaths (25+)', title = 'C  Attributable ASCVD deaths, 2023') +
  theme_iscience(10.5)

p1d <- ggplot(subset(d23_3, measure_id == 2), aes(x = location_name, y = val_num25, fill = location_name)) +
  geom_col(width = 0.6, show.legend = FALSE) +
  geom_errorbar(aes(ymin = lower_num25, ymax = upper_num25), width = 0.18, linewidth = 0.45) +
  scale_fill_manual(values = country_cols) +
  scale_y_continuous(labels = comma) +
  labs(x = NULL, y = 'Attributable DALYs (25+)', title = 'D  Attributable ASCVD DALYs, 2023') +
  theme_iscience(10.5)

d23_core$location_name <- factor(d23_core$location_name,
                                 c('China', 'Japan', 'Republic of Korea', 'East Asia', 'High-income Asia Pacific', 'Global'))
p1e <- ggplot(subset(d23_core, measure_id == 1), aes(x = location_name, y = val_asr25, fill = location_name)) +
  geom_col(width = 0.62, show.legend = FALSE) +
  geom_errorbar(aes(ymin = lower_asr25, ymax = upper_asr25), width = 0.2, linewidth = 0.45) +
  scale_fill_manual(values = country_cols) +
  labs(x = NULL, y = 'ASR per 100,000 (adults 25+)', title = 'E  Age-standardized death rate, 2023') +
  theme_iscience(10.5) + theme(axis.text.x = element_text(angle = 28, hjust = 1))

p1f <- ggplot(subset(d23_core, measure_id == 2), aes(x = location_name, y = val_asr25, fill = location_name)) +
  geom_col(width = 0.62, show.legend = FALSE) +
  geom_errorbar(aes(ymin = lower_asr25, ymax = upper_asr25), width = 0.2, linewidth = 0.45) +
  scale_fill_manual(values = country_cols) +
  labs(x = NULL, y = 'ASR per 100,000 (adults 25+)', title = 'F  Age-standardized DALY rate, 2023') +
  theme_iscience(10.5) + theme(axis.text.x = element_text(angle = 28, hjust = 1))

fig1 <- (p1a | p1b) / (p1c | p1d) / (p1e | p1f)
save_pub_fig(fig1, 'Figure 1', 12, 12.5)

# ==============================================================================
# Figure 2: trends in SEV, attributable share and joinpoint-fitted ASRs, 1990-2023
# ==============================================================================
sev_ts <- subset(sev_df, location_id %in% c(6, 67, 68) & sex_id == 3)
sev_ts$location_name <- factor(sev_ts$location_name, loc_levels)
p2a <- ggplot(sev_ts, aes(year, sev_asr25, colour = location_name, fill = location_name)) +
  geom_ribbon(aes(ymin = sev_asr25_lo, ymax = sev_asr25_hi), alpha = 0.14, colour = NA) +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(values = country_cols, name = NULL) +
  scale_fill_manual(values = country_cols, name = NULL) +
  labs(x = 'Year', y = 'Age-standardized SEV (%)', title = 'A  Low physical activity exposure (SEV), 1990-2023') +
  theme_iscience(10.5) + theme(legend.position = 'top')

tot_ts <- subset(tot_df, location_id %in% c(6, 67, 68) & sex_id == 3 & cause_id == 999 & measure_id == 1)
tot_ts$location_name <- factor(tot_ts$location_name, loc_levels)
p2b <- ggplot(tot_ts, aes(year, attributable_share_asr_pct, colour = location_name)) +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(values = country_cols, name = NULL) +
  labs(x = 'Year', y = 'Attributable fraction of 3-ASCVD (%)', title = 'B  Attributable share of total 3-ASCVD death ASR') +
  theme_iscience(10.5) + theme(legend.position = 'top')

make_jp_panel <- function(loc, meas, tag_lbl) {
  zf <- subset(jp_fit, location == loc & measure == meas)
  zs <- subset(jp_seg, location == loc & measure == meas)
  ui_sub <- subset(asr_df, location_name == loc & sex_id == 3 & cause_id == 491 &
                   measure_name == ifelse(meas == 'Deaths', 'Deaths', 'DALYs (Disability-Adjusted Life Years)'))
  zf <- merge(zf, ui_sub[, c('year', 'lower_asr25', 'upper_asr25')], by = 'year')
  brks <- unique(c(zs$start[-1]))
  p <- ggplot(zf, aes(year)) +
    geom_ribbon(aes(ymin = pmax(lower_asr25, 0), ymax = upper_asr25), fill = country_cols[[loc]], alpha = 0.12) +
    geom_point(aes(y = observed), colour = 'grey30', size = 1.2) +
    geom_line(aes(y = fitted), colour = country_cols[[loc]], linewidth = 0.9) +
    labs(x = 'Year',
         y = ifelse(meas == 'Deaths', 'Death ASR per 100,000', 'DALY ASR per 100,000'),
         title = sprintf('%s  %s: %s', tag_lbl, loc, ifelse(meas == 'Deaths', 'Mortality ASR', 'DALY ASR'))) +
    scale_x_continuous(breaks = seq(1990, 2023, 5)) +
    theme_iscience(10.5)
  if (length(brks) > 0) {
    p <- p + geom_vline(xintercept = brks, linetype = 'dashed', colour = 'grey45', linewidth = 0.4)
  }
  # Segment-specific APCs (labelled at segment midpoints; * = 95% CI excludes 0) and overall AAPC (95% CI)
  y_top <- max(zf$upper_asr25, na.rm = TRUE)
  seg_lab <- data.frame(
    year = (zs$start + zs$end) / 2,
    y = y_top * ifelse(seq_len(nrow(zs)) %% 2 == 1, 0.80, 0.70),
    label = sprintf('%d–%d\nAPC %.2f%%%s', zs$start, zs$end, zs$APC,
                    ifelse(zs$APC_low > 0 | zs$APC_up < 0, '*', ''))
  )
  za <- subset(jp_aapc, location == loc & measure == meas)
  p <- p +
    geom_text(data = seg_lab, aes(x = year, y = y, label = label), size = 2.5, lineheight = 0.9, colour = 'grey15') +
    annotate('label', x = 2023, y = y_top * 0.98, hjust = 1, vjust = 1, size = 2.9, label.size = 0.2,
             label = sprintf('AAPC 1990–2023: %.2f%% (95%% CI %.2f to %.2f)', za$AAPC, za$AAPC_low, za$AAPC_up))
  p
}

p2c <- make_jp_panel('China', 'Deaths', 'C')
p2d <- make_jp_panel('China', 'DALYs',  'D')
p2e <- make_jp_panel('Japan', 'Deaths', 'E')
p2f <- make_jp_panel('Japan', 'DALYs',  'F')
p2g <- make_jp_panel('Republic of Korea', 'Deaths', 'G')
p2h <- make_jp_panel('Republic of Korea', 'DALYs',  'H')

fig2 <- (p2a | p2b) / (p2c | p2d) / (p2e | p2f) / (p2g | p2h)
save_pub_fig(fig2, 'Figure 2', 12, 14.5)

# ==============================================================================
# Figure 3: age- and sex-specific attributable ASCVD rates, 2023
# ==============================================================================
ages15 <- w_df$age_id
age_short <- sub(' years', '', w_df$age_name)
lpa23_age <- subset(lpa_raw, location_id %in% c(6, 67, 68) & year == 2023 & age_id %in% ages15 &
                    cause_id == 491 & sex_id %in% c(1, 2) & metric_id == 3)
lpa23_age$age_f <- factor(lpa23_age$age_id, ages15, age_short)
lpa23_age$sex_name <- factor(lpa23_age$sex_name, c('Male', 'Female'))

cross_40 <- read_table('sex_age_crossover_40plus_MC.csv')

make_age_sex_panel <- function(loc, mid, tag_lbl) {
  m_lbl <- ifelse(mid == 1, 'Deaths', 'DALYs')
  sub_a <- subset(lpa23_age, location_name == loc & measure_id == mid)
  cr_age <- subset(cross_40, location == loc & measure == m_lbl)$crossover_age_pt[1]
  # Map continuous age (27.5 -> x=1, 97.5 -> x=15)
  x_cr <- 1 + (cr_age - 27.5) / 5
  lbl_x <- ifelse(x_cr > 10.5, x_cr - 0.25, x_cr + 0.25)
  lbl_hj <- ifelse(x_cr > 10.5, 1, 0)

  ggplot(sub_a, aes(x = as.numeric(age_f), y = val, colour = sex_name, fill = sex_name)) +
    geom_hline(yintercept = 0, linetype = 'dotted', colour = 'grey60') +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.15, colour = NA) +
    geom_line(linewidth = 0.85) +
    geom_point(size = 1.5) +
    geom_vline(xintercept = x_cr, linetype = 'dashed', colour = 'grey30', linewidth = 0.45) +
    annotate('text', x = lbl_x, y = max(sub_a$upper) * 0.88,
             label = sprintf('Crossover ~%.0fy', cr_age), hjust = lbl_hj, size = 3.1, fontface = 'italic') +
    scale_x_continuous(breaks = 1:15, labels = age_short) +
    scale_colour_manual(values = c('Male' = '#3C5488', 'Female' = '#E64B35'), name = NULL) +
    scale_fill_manual(values = c('Male' = '#3C5488', 'Female' = '#E64B35'), name = NULL) +
    labs(x = 'Age group (years)',
         y = ifelse(mid == 1, 'Death rate per 100,000', 'DALY rate per 100,000'),
         title = sprintf('%s  %s (%s, 2023)', tag_lbl, loc, ifelse(mid == 1, 'Mortality', 'DALYs'))) +
    theme_iscience(10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8), legend.position = 'top')
}

fig3 <- (make_age_sex_panel('China', 1, 'A') | make_age_sex_panel('Japan', 1, 'B') | make_age_sex_panel('Republic of Korea', 1, 'C')) /
        (make_age_sex_panel('China', 2, 'D') | make_age_sex_panel('Japan', 2, 'E') | make_age_sex_panel('Republic of Korea', 2, 'F'))
save_pub_fig(fig3, 'Figure 3', 14.5, 8.8)

# ==============================================================================
# Figure 5: BAPC projections to 2035 and WHO GAPPA 2030 scenarios
# ==============================================================================
b_ascvd <- subset(bapc_asr, cause == 'ASCVD')
b_ascvd$location <- factor(b_ascvd$location, loc_levels)

# Build scenario overlay lines (2023-2035)
b_proj <- subset(b_ascvd, year >= 2023)
b_proj$ramp <- pmin(1, pmax(0, (b_proj$year - 2023) / 7))
b_scen <- rbind(
  data.frame(b_proj[, c('location', 'measure', 'year')], scenario = 'Historical trend (BAPC)',
             asr = b_proj$asr25, count = b_proj$tot_count),
  data.frame(b_proj[, c('location', 'measure', 'year')], scenario = 'WHO GAPPA target (-15% by 2030)',
             asr = b_proj$asr25 * (1 - 0.15 * b_proj$ramp), count = b_proj$tot_count * (1 - 0.15 * b_proj$ramp)),
  data.frame(b_proj[, c('location', 'measure', 'year')], scenario = 'Accelerated target (-30% by 2030)',
             asr = b_proj$asr25 * (1 - 0.30 * b_proj$ramp), count = b_proj$tot_count * (1 - 0.30 * b_proj$ramp))
)
b_scen$scenario <- factor(b_scen$scenario, c('Historical trend (BAPC)', 'WHO GAPPA target (-15% by 2030)', 'Accelerated target (-30% by 2030)'))

make_f5_asr <- function(meas, tag_lbl) {
  bh <- subset(b_ascvd, measure == meas & year <= 2023)
  bf <- subset(b_ascvd, measure == meas & year >= 2023)
  bs <- subset(b_scen, measure == meas)
  ggplot() +
    geom_ribbon(data = bf, aes(x = year, ymin = asr25_lo, ymax = asr25_hi, fill = location), alpha = 0.15) +
    geom_line(data = bh, aes(x = year, y = asr25, colour = location), linewidth = 0.85) +
    geom_line(data = bs, aes(x = year, y = asr, colour = location, linetype = scenario), linewidth = 0.8) +
    geom_vline(xintercept = 2023, linetype = 'dotted', colour = 'grey40') +
    facet_wrap(~ location, scales = 'free_y', nrow = 1) +
    scale_colour_manual(values = country_cols, guide = 'none') +
    scale_fill_manual(values = country_cols, guide = 'none') +
    scale_linetype_manual(values = c('solid', 'dashed', 'dotted'), name = '2024-2035 trajectory') +
    labs(x = 'Year', y = ifelse(meas == 'Deaths', 'Death ASR per 100,000 (25+)', 'DALY ASR per 100,000 (25+)'),
         title = sprintf('%s  Projected age-standardized ASCVD %s rate (with 95%% PPI & policy scenarios)', tag_lbl, ifelse(meas == 'Deaths', 'death', 'DALY'))) +
    expand_limits(y = 0) + theme_iscience(10.5) + theme(legend.position = 'top')
}

# Projected counts by age band, 2023 vs 2035
ba_2335 <- subset(bapc_age, cause == 'ASCVD' & year %in% c(2023, 2035))
ba_2335$age_band <- ifelse(ba_2335$age_id %in% 10:17, '25-64 years',
                    ifelse(ba_2335$age_id %in% 18:20, '65-79 years', '80+ years'))
ba_sum <- aggregate(pred_count ~ location + measure + year + age_band, data = ba_2335, FUN = sum)
ba_sum$location <- factor(ba_sum$location, loc_levels)
ba_sum$age_band <- factor(ba_sum$age_band, c('25-64 years', '65-79 years', '80+ years'))
ba_sum$year_f <- factor(ba_sum$year)

make_f5_band <- function(meas, tag_lbl) {
  zb <- subset(ba_sum, measure == meas)
  ggplot(zb, aes(x = year_f, y = pred_count, fill = age_band)) +
    geom_col(width = 0.58) +
    facet_wrap(~ location, scales = 'free_y', nrow = 1) +
    scale_fill_manual(values = c('25-64 years' = '#91D1C2', '65-79 years' = '#4DBBD5', '80+ years' = '#E64B35'),
                      name = 'Age band') +
    scale_y_continuous(labels = comma) +
    labs(x = 'Year', y = ifelse(meas == 'Deaths', 'Projected deaths (25+)', 'Projected DALYs (25+)'),
         title = sprintf('%s  Age concentration of absolute attributable ASCVD %s, 2023 vs 2035', tag_lbl, ifelse(meas == 'Deaths', 'deaths', 'DALYs'))) +
    theme_iscience(10.5) + theme(legend.position = 'top')
}

fig5 <- make_f5_asr('Deaths', 'A') / make_f5_asr('DALYs', 'B') / make_f5_band('Deaths', 'C') / make_f5_band('DALYs', 'D')
save_pub_fig(fig5, 'Figure 5', 13, 14)

# ==============================================================================
# Supplementary figures:
# eFigure 1-3: Subtype-by-age-and-sex burden in 2023 for China, Japan, Republic of Korea
# eFigure 4-6: Full 15-age-group BAPC count trajectories (1990-2035, with 95% PPI) for China, Japan, Korea
# eFigure 7: Five-year holdout temporal validation (2019-2023) across countries & subtypes
# ==============================================================================
make_supp_agesex_country <- function(loc_id_val, loc_lbl, stem) {
  sub <- subset(lpa_raw, location_id == loc_id_val & year == 2023 & age_id %in% ages15 &
                cause_id %in% c(493, 495, 502) & sex_id %in% c(1, 2))
  sub$age_f <- factor(sub$age_id, ages15, age_short)
  sub$subtype <- factor(sub$cause_id, c(493, 495, 502), c('Ischemic heart disease', 'Ischemic stroke', 'Lower extremity PAD'))

  p_cnt <- function(mid, ttl) {
    z <- subset(sub, measure_id == mid & metric_id == 1)
    ggplot(z, aes(x = age_f, y = val, fill = subtype)) +
      geom_col(width = 0.72) + facet_wrap(~ sex_name, ncol = 2) +
      scale_fill_manual(values = c('#E64B35', '#4DBBD5', '#00A087'), name = NULL) +
      scale_y_continuous(labels = comma) +
      labs(x = 'Age group (years)', y = 'Number', title = ttl) +
      theme_iscience(9.5) + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7.5), legend.position = 'top')
  }
  p_rt <- function(mid, ttl) {
    z <- subset(sub, measure_id == mid & metric_id == 3)
    ggplot(z, aes(x = age_f, y = val, colour = sex_name, group = sex_name)) +
      geom_line(linewidth = 0.75) + geom_point(size = 1.2) +
      facet_wrap(~ subtype, scales = 'free_y', nrow = 1) +
      scale_colour_manual(values = c('Male' = '#3C5488', 'Female' = '#E64B35'), name = NULL) +
      labs(x = 'Age group (years)', y = 'Rate per 100,000', title = ttl) +
      theme_iscience(9.5) + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7.5), legend.position = 'top')
  }
  g <- (p_cnt(1, paste0('A  ', loc_lbl, ': Subtype attributable deaths by age and sex, 2023')) /
        p_rt(1,  paste0('B  ', loc_lbl, ': Subtype attributable death rates per 100,000, 2023')) /
        p_cnt(2, paste0('C  ', loc_lbl, ': Subtype attributable DALYs by age and sex, 2023')) /
        p_rt(2,  paste0('D  ', loc_lbl, ': Subtype attributable DALY rates per 100,000, 2023')))
  save_pub_fig(g, stem, 12.5, 13.5)
}
make_supp_agesex_country(6,  'China', 'eFigure 1')
make_supp_agesex_country(67, 'Japan', 'eFigure 2')
make_supp_agesex_country(68, 'Republic of Korea', 'eFigure 3')

make_supp_bapc_country <- function(loc_lbl, stem) {
  sub <- subset(bapc_age, location == loc_lbl & cause == 'ASCVD')
  sub$age_name <- factor(sub$age_name, w_df$age_name)
  mk_one <- function(meas, tag_l) {
    z <- subset(sub, measure == meas)
    ggplot(z, aes(x = year)) +
      geom_ribbon(data = subset(z, year >= 2023), aes(ymin = pred_count_lo, ymax = pred_count_hi), fill = '#E64B35', alpha = 0.22) +
      geom_line(data = subset(z, year <= 2023), aes(y = pred_count), colour = '#3C5488', linewidth = 0.65) +
      geom_point(data = subset(z, year <= 2023), aes(y = gbd_obs_unrounded), colour = 'grey25', size = 0.55) +
      geom_line(data = subset(z, year >= 2023), aes(y = pred_count), colour = '#E64B35', linewidth = 0.75) +
      geom_vline(xintercept = 2023, linetype = 'dashed', colour = 'grey50', linewidth = 0.35) +
      facet_wrap(~ age_name, scales = 'free_y', ncol = 5) +
      scale_y_continuous(labels = comma) +
      labs(x = 'Year', y = meas, title = sprintf('%s  %s: Age-specific BAPC %s projections (1990-2035, 95%% PPI)', tag_l, loc_lbl, ifelse(meas == 'DALYs', 'DALY', 'death'))) +
      theme_iscience(9) + theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 7.5))
  }
  g <- mk_one('Deaths', 'A') / mk_one('DALYs', 'B')
  save_pub_fig(g, stem, 13.5, 12.5)
}
make_supp_bapc_country('China', 'eFigure 4')
make_supp_bapc_country('Japan', 'eFigure 5')
make_supp_bapc_country('Republic of Korea', 'eFigure 6')

# eFigure 7: 5-year holdout temporal validation (summed across ages per year, 1990-2023, masking 2019-2023)
val_yr <- aggregate(cbind(observed, pred_mean) ~ location + cause + measure + year, data = val_age, FUN = sum)
val_sd <- aggregate(I(pred_sd^2) ~ location + cause + measure + year, data = val_age, FUN = sum)
names(val_sd)[5] <- 'var_sum'
val_yr <- merge(val_yr, val_sd, by = c('location', 'cause', 'measure', 'year'))
val_yr$lo <- pmax(val_yr$pred_mean - 1.96 * sqrt(val_yr$var_sum), 0)
val_yr$hi <- val_yr$pred_mean + 1.96 * sqrt(val_yr$var_sum)
val_ascvd <- subset(val_yr, cause == 'ASCVD')
val_ascvd$location <- factor(val_ascvd$location, loc_levels)

efig7 <- ggplot(val_ascvd, aes(x = year)) +
  geom_ribbon(data = subset(val_ascvd, year >= 2019), aes(ymin = lo, ymax = hi), fill = '#E64B35', alpha = 0.22) +
  geom_line(aes(y = observed, colour = 'Observed GBD 2023'), linewidth = 0.8) +
  geom_point(data = subset(val_ascvd, year >= 2019), aes(y = observed, colour = 'Observed GBD 2023'), size = 1.4) +
  geom_line(data = subset(val_ascvd, year >= 2019), aes(y = pred_mean, colour = 'Holdout forecast (trained 1990-2018)'),
            linewidth = 0.85, linetype = 'dashed') +
  geom_vline(xintercept = 2018.5, linetype = 'dotted', colour = 'grey40') +
  facet_wrap(~ measure + location, scales = 'free_y', ncol = 3) +
  scale_colour_manual(values = c('Observed GBD 2023' = '#3C5488', 'Holdout forecast (trained 1990-2018)' = '#E64B35'), name = NULL) +
  scale_y_continuous(labels = comma) +
  labs(x = 'Year', y = 'Attributable ASCVD burden (adults 25+)',
       title = 'Five-year out-of-sample temporal validation (training 1990-2018, holdout 2019-2023)') +
  theme_iscience(10.5) + theme(legend.position = 'top')
save_pub_fig(efig7, 'eFigure 7', 12, 7.5)

cat('Figures done.\n')
