#!/usr/bin/env Rscript
# Main tables as CSV files (numeric columns plus the formatted cells shown in the manuscript).
#   Table 1:  2023 SEV, PAF and all-risk ASRs; attributable deaths and DALYs (counts and 25+ ASRs) in 1990
#             and 2023, with regional and global benchmarks.
#   Table 2A: four-factor decomposition of the 1990-2023 change (both sexes).
#   Table 2B: 2035 BAPC projections, holdout validation, and WHO GAPPA scenarios.
# Composite ASCVD PAF = attributable 25+ ASR / all-risk (IHD + ischemic stroke + PAD) 25+ ASR; its 95% UI
# scales the relative GBD 95% UI of the GBD-reported age-standardized PAF.

source(file.path(getOption('lpa.repo_root', '.'), 'R', '00_config.R'))

asr_df <- read_table('LPA_ASR_PAF_1990_2023_all_locations.csv')
sev_df <- read_table('SEV_summary_1990_2023.csv')
tot_df <- read_table('Total_vs_Attributable_3ASCVD_1990_2023.csv')
dec_df <- read_table('decomposition_4factor_1990_2023.csv')
bapc_val <- read_table('BAPC_validation_metrics.csv')
scen_df <- read_table('WHO_GAPPA_2030_scenarios_2024_2035.csv')
w_df <- read_table('gbd2023_standard_weights_25plus.csv')
tot_raw <- read_input('total')
tot_raw <- subset(tot_raw, metric_id == 3 & cause_id %in% c(493, 495, 502) & age_id %in% w_df$age_id)

fmt_int <- function(x) formatC(round(x), format = 'd', big.mark = ',')
fmt_f <- function(x, d = 2) formatC(x, format = 'f', digits = d, big.mark = ',')
fmt_ui_int <- function(v, lo, hi) sprintf('%s (%s to %s)', fmt_int(v), fmt_int(lo), fmt_int(hi))
fmt_ui_f <- function(v, lo, hi, d = 2) sprintf('%s (%s to %s)', fmt_f(v, d), fmt_f(lo, d), fmt_f(hi, d))
fmt_signed <- function(x) ifelse(round(x) >= 0, paste0('+', fmt_int(x)), paste0('-', fmt_int(abs(x))))

# All-risk composite ASCVD 25+ ASR per 100,000
tot3_asr25 <- function(loc_id, sid, yr, mid) {
  z <- subset(tot_raw, location_id == loc_id & sex_id == sid & year == yr & measure_id == mid)
  by_age <- tapply(z$val, z$age_id, sum)
  sum(by_age[as.character(w_df$age_id)] * w_df$w_25plus, na.rm = TRUE)
}
composite_paf <- function(r, loc_id, sid, yr, mid) {
  pct <- 100 * r$val_asr25 / tot3_asr25(loc_id, sid, yr, mid)
  c(pct, pct * r$lower_paf_asr / r$val_paf_asr, pct * r$upper_paf_asr / r$val_paf_asr)
}
get_asr <- function(loc_id, sid, cid, mid, yr)
  asr_df[asr_df$location_id == loc_id & asr_df$sex_id == sid & asr_df$cause_id == cid &
         asr_df$measure_id == mid & asr_df$year == yr, ][1, ]

# ---- Table 1 ----
t1 <- list()
t1_locs <- list(c(6, 'China'), c(67, 'Japan'), c(68, 'Republic of Korea'),
                c(5, 'East Asia (benchmark)'), c(65, 'High-income Asia Pacific (benchmark)'), c(1, 'Global (benchmark)'))
for (L in t1_locs) {
  loc_id <- as.numeric(L[1]); is_core <- loc_id %in% core_locs
  strata <- if (is_core) list(c(3, 491, 'ASCVD (both sexes)'), c(2, 491, 'Female (ASCVD)'), c(1, 491, 'Male (ASCVD)'),
                              c(3, 493, 'Ischemic heart disease'), c(3, 495, 'Ischemic stroke'), c(3, 502, 'Lower extremity PAD'))
            else list(c(3, 491, 'ASCVD (both sexes)'))
  for (st in strata) {
    sid <- as.numeric(st[1]); cid <- as.numeric(st[2])
    d90 <- get_asr(loc_id, sid, cid, 1, 1990); d23 <- get_asr(loc_id, sid, cid, 1, 2023)
    y90 <- get_asr(loc_id, sid, cid, 2, 1990); y23 <- get_asr(loc_id, sid, cid, 2, 2023)
    if (cid == 491) {
      sv <- sev_df[sev_df$location_id == loc_id & sev_df$sex_id == sid & sev_df$year == 2023, ][1, ]
      sev <- c(sv$sev_asr25, sv$sev_asr25_lo, sv$sev_asr25_hi)
      paf <- composite_paf(d23, loc_id, sid, 2023, 1)
      all_d <- tot3_asr25(loc_id, sid, 2023, 1); all_y <- tot3_asr25(loc_id, sid, 2023, 2)
      all_str <- sprintf('%s / %s', fmt_f(all_d, 1), fmt_f(all_y, 1))
    } else {
      sev <- c(NA, NA, NA)
      paf <- 100 * c(d23$val_paf_asr, d23$lower_paf_asr, d23$upper_paf_asr)
      g <- function(m) tot_df[tot_df$location_id == loc_id & tot_df$sex_id == 3 & tot_df$cause_id == cid &
                              tot_df$measure_id == m & tot_df$year == 2023, 'tot_asr25'][1]
      all_d <- g(1); all_y <- g(2)
      all_str <- sprintf('%s / %s', fmt_f(all_d, 2), fmt_f(all_y, 1))
    }
    t1[[length(t1) + 1]] <- data.frame(
      location = L[2], stratum = st[3],
      sev_2023 = sev[1], sev_2023_lo = sev[2], sev_2023_hi = sev[3],
      death_paf_2023 = paf[1], death_paf_2023_lo = paf[2], death_paf_2023_hi = paf[3],
      allrisk_death_asr_2023 = all_d, allrisk_daly_asr_2023 = all_y,
      deaths_1990 = d90$val_num25, deaths_2023 = d23$val_num25, death_asr_1990 = d90$val_asr25, death_asr_2023 = d23$val_asr25,
      dalys_2023 = y23$val_num25, daly_asr_1990 = y90$val_asr25, daly_asr_2023 = y23$val_asr25,
      `2023 SEV, % (95% UI)` = if (is.na(sev[1])) '-' else fmt_ui_f(sev[1], sev[2], sev[3], 1),
      `2023 Death PAF, % (95% UI)` = fmt_ui_f(paf[1], paf[2], paf[3], 2),
      `2023 All-risk ASR, Deaths / DALYs` = all_str,
      `1990 Attributable Deaths (95% UI)` = fmt_ui_int(d90$val_num25, d90$lower_num25, d90$upper_num25),
      `2023 Attributable Deaths (95% UI)` = fmt_ui_int(d23$val_num25, d23$lower_num25, d23$upper_num25),
      `1990 Death ASR (95% UI)` = fmt_ui_f(d90$val_asr25, d90$lower_asr25, d90$upper_asr25),
      `2023 Death ASR (95% UI)` = fmt_ui_f(d23$val_asr25, d23$lower_asr25, d23$upper_asr25),
      `2023 Attributable DALYs (95% UI)` = fmt_ui_int(y23$val_num25, y23$lower_num25, y23$upper_num25),
      `1990 DALY ASR (95% UI)` = fmt_ui_f(y90$val_asr25, y90$lower_asr25, y90$upper_asr25),
      `2023 DALY ASR (95% UI)` = fmt_ui_f(y23$val_asr25, y23$lower_asr25, y23$upper_asr25),
      check.names = FALSE)
  }
}
write_table(do.call(rbind, t1), 'Table1.csv')

# ---- Table 2A: four-factor decomposition, 1990-2023 ----
t2a <- subset(dec_df, location_id %in% core_locs & sex_id == 3)
t2a <- t2a[order(match(t2a$location_id, core_locs), match(t2a$cause_id, c(491, 493, 495, 502)), t2a$measure_id), ]
t2a_out <- data.frame(
  location = t2a$location_name, outcome = t2a$cause_name, measure = t2a$measure_name,
  net_change = t2a$net_change, net_change_lo = t2a$diff_lo, net_change_hi = t2a$diff_hi,
  population_growth = t2a$pop_growth, population_aging = t2a$aging,
  risk_deleted_rate = t2a$base_rate_change, risk_deleted_rate_lo = t2a$r_lo, risk_deleted_rate_hi = t2a$r_hi,
  exposure_paf = t2a$paf_change, exposure_paf_lo = t2a$p_lo, exposure_paf_hi = t2a$p_hi,
  `Net change, 1990-2023 (95% UI)` = fmt_ui_int(t2a$net_change, t2a$diff_lo, t2a$diff_hi),
  `Population growth` = fmt_signed(t2a$pop_growth),
  `Population aging` = fmt_signed(t2a$aging),
  `Risk-deleted rate change (95% UI)` = sprintf('%s (%s to %s)', fmt_signed(t2a$base_rate_change), fmt_int(t2a$r_lo), fmt_int(t2a$r_hi)),
  `Physical activity exposure (PAF) change (95% UI)` = sprintf('%s (%s to %s)', fmt_signed(t2a$paf_change), fmt_int(t2a$p_lo), fmt_int(t2a$p_hi)),
  check.names = FALSE)
write_table(t2a_out, 'Table2A_decomposition.csv')

# ---- Table 2B: 2035 projections, validation and WHO GAPPA scenarios ----
t2b <- list()
for (loc_id in core_locs) for (mid in 1:2) {
  ln <- core_names[[as.character(loc_id)]]; mn <- c('Deaths', 'DALYs')[mid]
  o23 <- get_asr(loc_id, 3, 491, mid, 2023)
  sc <- scen_df[scen_df$location == ln & scen_df$measure == mn, ][1, ]
  vm <- bapc_val[bapc_val$location == ln & bapc_val$cause == 'ASCVD' & bapc_val$measure == mn, ][1, ]
  t2b[[length(t2b) + 1]] <- data.frame(
    location = ln, measure = mn,
    count_2023 = o23$val_num25, asr_2023 = o23$val_asr25,
    count_2035 = sc$sq_2035_cnt, count_2035_lo = sc$sq_2035_cnt_lo, count_2035_hi = sc$sq_2035_cnt_hi,
    asr_2035 = sc$sq_2035_asr, asr_2035_lo = sc$sq_2035_asr_lo, asr_2035_hi = sc$sq_2035_asr_hi,
    holdout_cov95 = vm$Cov95, holdout_wape = vm$WAPE,
    who15_count_2035 = sc$who15_2035_cnt, who15_asr_2035 = sc$who15_2035_asr,
    averted15 = sc$avert15, averted15_lo = sc$avert15_lo, averted15_hi = sc$avert15_hi,
    averted30 = sc$avert30, averted30_lo = sc$avert30_lo, averted30_hi = sc$avert30_hi,
    `2023 Observed Count / ASR` = sprintf('%s / %s', fmt_int(o23$val_num25), fmt_f(o23$val_asr25)),
    `2035 Projected Count (95% PPI)` = fmt_ui_int(sc$sq_2035_cnt, sc$sq_2035_cnt_lo, sc$sq_2035_cnt_hi),
    `2035 Projected ASR (95% PPI)` = fmt_ui_f(sc$sq_2035_asr, sc$sq_2035_asr_lo, sc$sq_2035_asr_hi),
    `Holdout 95% PPI Coverage / WAPE` = sprintf('%.1f%% / %.1f%%', vm$Cov95, vm$WAPE),
    `WHO GAPPA (-15% by 2030): 2035 Count / ASR` = sprintf('%s / %s', fmt_int(sc$who15_2035_cnt), fmt_f(sc$who15_2035_asr)),
    `Cumulative Averted Burden, 2024-2035: -15% Target (95% PPI)` = fmt_ui_int(sc$avert15, sc$avert15_lo, sc$avert15_hi),
    `Cumulative Averted Burden, 2024-2035: -30% Target (95% PPI)` = fmt_ui_int(sc$avert30, sc$avert30_lo, sc$avert30_hi),
    check.names = FALSE)
}
write_table(do.call(rbind, t2b), 'Table2B_projections.csv')

# ---- Annual SEV and age-standardized PAFs, 1990-2023 (source data for eTable 11) ----
ann <- list()
for (mid in 1:2) for (loc_id in core_locs) for (sid in c(3, 2, 1)) for (yr in 1990:2023) {
  sv <- sev_df[sev_df$location_id == loc_id & sev_df$sex_id == sid & sev_df$year == yr, ][1, ]
  row <- data.frame(location = core_names[[as.character(loc_id)]], sex = c('Male', 'Female', 'Both')[sid], year = yr,
                    measure = c('Deaths', 'DALYs')[mid], sev = sv$sev_asr25, sev_lo = sv$sev_asr25_lo, sev_hi = sv$sev_asr25_hi)
  for (k in list(c(493, 'ihd'), c(495, 'stroke'), c(502, 'pad'), c(491, 'ascvd'))) {
    cid <- as.numeric(k[1]); rr <- get_asr(loc_id, sid, cid, mid, yr)
    v <- if (cid == 491) composite_paf(rr, loc_id, sid, yr, mid) else 100 * c(rr$val_paf_asr, rr$lower_paf_asr, rr$upper_paf_asr)
    row[[paste0('paf_', k[2])]] <- v[1]; row[[paste0('paf_', k[2], '_lo')]] <- v[2]; row[[paste0('paf_', k[2], '_hi')]] <- v[3]
  }
  ann[[length(ann) + 1]] <- row
}
write_table(do.call(rbind, ann), 'SEV_PAF_annual_1990_2023_by_country_sex_cause.csv')
cat('Tables done.\n')
