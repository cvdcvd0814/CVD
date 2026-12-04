#!/usr/bin/env Rscript
# Age standardization (adults >=25 years), exposure (SEV), attributable fractions, all-risk ASCVD burden,
# and cross-country rate ratios.
#   1. Recover the GBD 2023 world standard population weights for ages >=25 years.
#   2. 25+ age-standardized rates (ASRs) and 95% UIs of attributable deaths and DALYs.
#   3. 25+ age-standardized SEV with Monte Carlo 95% UIs.
#   4. All-risk ASCVD (ischemic heart disease + ischemic stroke + PAD) counts and 25+ ASRs.
#   5. Cross-country rate ratios with Monte Carlo 95% UIs.

source(file.path(getOption('lpa.repo_root', '.'), 'R', '00_config.R'))
set.seed(SEED)

cat('Loading GBD 2023 inputs...\n')
lpa <- read_input('lpa')
tot <- read_input('total')
sev <- read_input('sev')

# ---- 1. GBD 2023 world standard population weights for ages >=25 years ----
# The 15 age-specific weights are recovered by least squares from GBD age-specific rates and the
# GBD age-standardized rate (age_id 27); attributable rates are zero below age 25.
sub15 <- subset(lpa, location_id %in% core_locs & metric_id == 3 & age_id %in% ages15 & cause_id == 491)
asr27 <- subset(lpa, location_id %in% core_locs & metric_id == 3 & age_id == 27 & cause_id == 491)
w_mat <- reshape(sub15[, c('measure_id', 'location_id', 'sex_id', 'year', 'age_id', 'val')],
                 idvar = c('measure_id', 'location_id', 'sex_id', 'year'), timevar = 'age_id', direction = 'wide')
m_w <- merge(asr27[, c('measure_id', 'location_id', 'sex_id', 'year', 'val')], w_mat,
             by = c('measure_id', 'location_id', 'sex_id', 'year'))
X_w <- as.matrix(m_w[, paste0('val.', ages15)])
W_gbd2023 <- as.numeric(qr.solve(X_w, m_w$val))
# Round to 8 decimals (precision of the GBD standard population table) and report the fit
W_gbd2023 <- round(W_gbd2023, 8)
S_25plus <- sum(W_gbd2023)
S_40plus <- sum(W_gbd2023[ages15 %in% ages12_40plus])
w_df <- data.frame(
  age_id = ages15,
  age_name = c(sprintf('%d-%d years', seq(25, 90, 5), seq(29, 94, 5)), '95+ years'),
  W_allage_gbd2023 = W_gbd2023,
  w_25plus = W_gbd2023 / S_25plus,
  w_40plus = ifelse(ages15 %in% ages12_40plus, W_gbd2023 / S_40plus, 0)
)
max_asr_gap <- max(abs(X_w %*% W_gbd2023 - m_w$val))
cat(sprintf('GBD 2023 S_25plus = %.8f, S_40plus = %.8f, max reconstruction gap = %.3e\n',
            S_25plus, S_40plus, max_asr_gap))
write_table(w_df, 'gbd2023_standard_weights_25plus.csv')

# ---- 2. 25+ ASRs of low-physical-activity-attributable burden ----
# Attributable rates are zero below age 25 in every GBD draw, so the 25+ ASR of each draw equals the
# GBD all-age ASR divided by S_25plus; the GBD 95% UI bounds are rescaled in the same way.
lpa_num25 <- subset(lpa, age_id == 157 & metric_id == 1)
lpa_crude25 <- subset(lpa, age_id == 157 & metric_id == 3)
lpa_paf25 <- subset(lpa, age_id == 157 & metric_id == 2)
lpa_asr27 <- subset(lpa, age_id == 27 & metric_id == 3)
lpa_paf27 <- subset(lpa, age_id == 27 & metric_id == 2)

keys_lpa <- c('location_id', 'location_name', 'sex_id', 'sex_name', 'cause_id', 'cause_name', 'measure_id', 'measure_name', 'year')
asr_summary <- merge(
  lpa_num25[, c(keys_lpa, 'val', 'lower', 'upper')],
  lpa_asr27[, c(keys_lpa, 'val', 'lower', 'upper')],
  by = keys_lpa, suffixes = c('_num25', '_asr_allage')
)
asr_summary <- merge(
  asr_summary,
  lpa_paf27[, c(keys_lpa, 'val', 'lower', 'upper')],
  by = keys_lpa
)
names(asr_summary)[(ncol(asr_summary)-2):ncol(asr_summary)] <- c('val_paf_asr', 'lower_paf_asr', 'upper_paf_asr')
asr_summary <- merge(
  asr_summary,
  lpa_paf25[, c(keys_lpa, 'val', 'lower', 'upper')],
  by = keys_lpa
)
names(asr_summary)[(ncol(asr_summary)-2):ncol(asr_summary)] <- c('val_paf25', 'lower_paf25', 'upper_paf25')

asr_summary$val_asr25   <- asr_summary$val_asr_allage / S_25plus
asr_summary$lower_asr25 <- asr_summary$lower_asr_allage / S_25plus
asr_summary$upper_asr25 <- asr_summary$upper_asr_allage / S_25plus

# 40+ ASR for PAD (cause_id 502; GBD does not estimate PAD below age 40)
asr_summary$val_asr40   <- ifelse(asr_summary$cause_id == 502, asr_summary$val_asr_allage / S_40plus, NA)
asr_summary$lower_asr40 <- ifelse(asr_summary$cause_id == 502, asr_summary$lower_asr_allage / S_40plus, NA)
asr_summary$upper_asr40 <- ifelse(asr_summary$cause_id == 502, asr_summary$upper_asr_allage / S_40plus, NA)

write_table(asr_summary, 'LPA_ASR_PAF_1990_2023_all_locations.csv')

# ---- 3. 25+ age-standardized SEV ----
sev15 <- subset(sev, age_id %in% ages15)
sev15$w25 <- w_df$w_25plus[match(sev15$age_id, w_df$age_id)]
sev25_calc <- aggregate(cbind(sev_asr25 = val * w25) ~ location_id + location_name + sex_id + sex_name + year,
                        data = sev15, FUN = sum)
sev27 <- subset(sev, age_id == 27)[, c('location_id', 'sex_id', 'year', 'val', 'lower', 'upper')]
names(sev27)[4:6] <- c('sev_asr_allage', 'sev_asr_allage_lower', 'sev_asr_allage_upper')
sev157 <- subset(sev, age_id == 157)[, c('location_id', 'sex_id', 'year', 'val', 'lower', 'upper')]
names(sev157)[4:6] <- c('sev_25plus_crude', 'sev_25plus_crude_lower', 'sev_25plus_crude_upper')
# Monte Carlo 95% UI (2,000 draws; correlation 0.8 across age groups, as GBD exposure draws are smooth across age)
sev_mc <- do.call(rbind, lapply(split(sev15, list(sev15$location_id, sev15$sex_id, sev15$year), drop = TRUE), function(df_s) {
  df_s <- df_s[match(ages15, df_s$age_id), ]
  B <- 2000
  z_common <- rnorm(B)
  draws <- matrix(0, nrow = B, ncol = 15)
  for (j in 1:15) {
    z_j <- sqrt(0.8) * z_common + sqrt(0.2) * rnorm(B)
    draws[, j] <- pmin(pmax(r_splitnorm(B, df_s$val[j], df_s$lower[j], df_s$upper[j], z_j), 0), 100)
  }
  asr_d <- as.numeric(draws %*% df_s$w25)
  data.frame(location_id = df_s$location_id[1], sex_id = df_s$sex_id[1], year = df_s$year[1],
             sev_asr25_lo = unname(quantile(asr_d, 0.025)),
             sev_asr25_hi = unname(quantile(asr_d, 0.975)))
}))
sev_full <- merge(merge(sev25_calc, sev_mc, by = c('location_id', 'sex_id', 'year')),
                  merge(sev27, sev157, by = c('location_id', 'sex_id', 'year')),
                  by = c('location_id', 'sex_id', 'year'))
sev_full <- sev_full[order(sev_full$location_id, sev_full$sex_id, sev_full$year), ]
write_table(sev_full, 'SEV_summary_1990_2023.csv')

# ---- 4. All-risk ASCVD (IHD + ischemic stroke + PAD): 25+ counts and ASRs ----
tot_core15 <- subset(tot, location_id %in% core_locs & measure_id %in% c(1, 2) & age_id %in% ages15 & cause_id %in% c(493, 495, 502))
# PAD is not estimated for ages 25-39; these cells are set to 0
grid_tot <- expand.grid(location_id = core_locs, sex_id = 1:3, cause_id = c(493, 495, 502),
                        measure_id = 1:2, metric_id = c(1, 3), year = 1990:2023, age_id = ages15,
                        KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
tot15 <- merge(grid_tot, tot_core15[, c('location_id', 'sex_id', 'cause_id', 'measure_id', 'metric_id', 'year', 'age_id', 'val', 'lower', 'upper')],
               by = c('location_id', 'sex_id', 'cause_id', 'measure_id', 'metric_id', 'year', 'age_id'), all.x = TRUE)
tot15$val[is.na(tot15$val)] <- 0
tot15$lower[is.na(tot15$lower)] <- 0
tot15$upper[is.na(tot15$upper)] <- 0

# Composite all-risk ASCVD (coded cause_id 999 = IHD + ischemic stroke + PAD)
tot15_ascvd <- aggregate(cbind(val, lower, upper) ~ location_id + sex_id + measure_id + metric_id + year + age_id,
                         data = tot15, FUN = sum)
tot15_ascvd$cause_id <- 999
tot15_all <- rbind(tot15[, names(tot15_ascvd)], tot15_ascvd)
tot15_all$w25 <- w_df$w_25plus[match(tot15_all$age_id, w_df$age_id)]

tot_num25 <- aggregate(val ~ location_id + sex_id + cause_id + measure_id + year,
                       data = subset(tot15_all, metric_id == 1), FUN = sum)
names(tot_num25)[6] <- 'tot_num25'
tot_asr25 <- aggregate(I(val * w25) ~ location_id + sex_id + cause_id + measure_id + year,
                       data = subset(tot15_all, metric_id == 3), FUN = sum)
names(tot_asr25)[6] <- 'tot_asr25'
tot_summary <- merge(tot_num25, tot_asr25, by = c('location_id', 'sex_id', 'cause_id', 'measure_id', 'year'))
# Monte Carlo 95% UIs (2,000 draws) for 1990 and 2023 counts and ASRs of all-risk ASCVD and subtypes
tot15_9023 <- subset(tot15, year %in% c(1990, 2023))
tot_ui_9023 <- do.call(rbind, lapply(split(tot15_9023, list(tot15_9023$location_id, tot15_9023$sex_id, tot15_9023$measure_id, tot15_9023$metric_id, tot15_9023$year), drop = TRUE), function(df_t) {
  B <- 2000
  out_rows <- list()
  sum_draws <- matrix(0, nrow = B, ncol = 15)
  for (cid in c(493, 495, 502)) {
    sub_c <- df_t[df_t$cause_id == cid, ]
    sub_c <- sub_c[match(ages15, sub_c$age_id), ]
    z_c <- rnorm(B)
    d_c <- matrix(0, nrow = B, ncol = 15)
    for (j in 1:15) {
      if (sub_c$val[j] > 0) {
        zj <- sqrt(0.5) * z_c + sqrt(0.5) * rnorm(B)
        d_c[, j] <- pmax(r_splitnorm(B, sub_c$val[j], sub_c$lower[j], sub_c$upper[j], zj), 0)
      }
    }
    sum_draws <- sum_draws + d_c
    stat_c <- if (df_t$metric_id[1] == 1) rowSums(d_c) else as.numeric(d_c %*% w_df$w_25plus)
    out_rows[[length(out_rows) + 1]] <- data.frame(
      location_id = df_t$location_id[1], sex_id = df_t$sex_id[1], cause_id = cid,
      measure_id = df_t$measure_id[1], metric_id = df_t$metric_id[1], year = df_t$year[1],
      lo = unname(quantile(stat_c, 0.025)), hi = unname(quantile(stat_c, 0.975))
    )
  }
  stat_all <- if (df_t$metric_id[1] == 1) rowSums(sum_draws) else as.numeric(sum_draws %*% w_df$w_25plus)
  out_rows[[length(out_rows) + 1]] <- data.frame(
    location_id = df_t$location_id[1], sex_id = df_t$sex_id[1], cause_id = 999,
    measure_id = df_t$measure_id[1], metric_id = df_t$metric_id[1], year = df_t$year[1],
    lo = unname(quantile(stat_all, 0.025)), hi = unname(quantile(stat_all, 0.975))
  )
  do.call(rbind, out_rows)
}))
tot_ui_num <- subset(tot_ui_9023, metric_id == 1); names(tot_ui_num)[7:8] <- c('tot_num25_lo', 'tot_num25_hi')
tot_ui_asr <- subset(tot_ui_9023, metric_id == 3); names(tot_ui_asr)[7:8] <- c('tot_asr25_lo', 'tot_asr25_hi')
tot_summary <- merge(tot_summary, tot_ui_num[, -5], by = c('location_id', 'sex_id', 'cause_id', 'measure_id', 'year'), all.x = TRUE)
tot_summary <- merge(tot_summary, tot_ui_asr[, -5], by = c('location_id', 'sex_id', 'cause_id', 'measure_id', 'year'), all.x = TRUE)
tot_summary$location_name <- core_names[as.character(tot_summary$location_id)]
tot_summary$cause_name <- c('493'='Ischemic heart disease', '495'='Ischemic stroke',
                            '502'='Lower extremity peripheral arterial disease', '999'='Total 3-ASCVD')[as.character(tot_summary$cause_id)]
# Attributable share: attributable 25+ count (or ASR) / all-risk 25+ count (or ASR)
lpa_for_tot <- asr_summary[, c('location_id', 'sex_id', 'cause_id', 'measure_id', 'year', 'val_num25', 'val_asr25')]
lpa_for_tot$cause_id[lpa_for_tot$cause_id == 491] <- 999
tot_summary <- merge(tot_summary, lpa_for_tot, by = c('location_id', 'sex_id', 'cause_id', 'measure_id', 'year'), all.x = TRUE)
tot_summary$attributable_share_num_pct <- 100 * tot_summary$val_num25 / tot_summary$tot_num25
tot_summary$attributable_share_asr_pct <- 100 * tot_summary$val_asr25 / tot_summary$tot_asr25
write_table(tot_summary, 'Total_vs_Attributable_3ASCVD_1990_2023.csv')

# ---- 5. Cross-country rate ratios (China/Japan, China/Republic of Korea) with Monte Carlo 95% UIs ----
# The relative-risk curve is shared across countries, so two sets of draws are reported (10,000 each):
# independent country draws, and draws with a shared component (correlation 0.75 across countries).
compute_rr_table <- function() {
  B <- 10000
  rows <- list()
  for (yr in c(1990, 2023)) {
    for (cid in c(491, 493, 495, 502)) {
      for (mid in c(1, 2)) {
        sub <- subset(asr_summary, year == yr & sex_id == 3 & cause_id == cid & measure_id == mid & location_id %in% core_locs)
        cn <- sub[sub$location_id == 6, ]
        jp <- sub[sub$location_id == 67, ]
        kr <- sub[sub$location_id == 68, ]
        # Independent draws; ratios use draws in which both rates are positive
        z_sh <- rnorm(B)
        d_cn_ind <- r_splitnorm(B, cn$val_asr25, cn$lower_asr25, cn$upper_asr25)
        d_jp_ind <- r_splitnorm(B, jp$val_asr25, jp$lower_asr25, jp$upper_asr25)
        d_kr_ind <- r_splitnorm(B, kr$val_asr25, kr$lower_asr25, kr$upper_asr25)
        # Draws with a shared relative-risk component (correlation 0.75 across countries)
        d_cn_sh <- r_splitnorm(B, cn$val_asr25, cn$lower_asr25, cn$upper_asr25, sqrt(0.75)*z_sh + sqrt(0.25)*rnorm(B))
        d_jp_sh <- r_splitnorm(B, jp$val_asr25, jp$lower_asr25, jp$upper_asr25, sqrt(0.75)*z_sh + sqrt(0.25)*rnorm(B))
        d_kr_sh <- r_splitnorm(B, kr$val_asr25, kr$lower_asr25, kr$upper_asr25, sqrt(0.75)*z_sh + sqrt(0.25)*rnorm(B))

        pos_cj_sh <- d_cn_sh > 0 & d_jp_sh > 0
        pos_ck_sh <- d_cn_sh > 0 & d_kr_sh > 0
        pos_cj_in <- d_cn_ind > 0 & d_jp_ind > 0
        pos_ck_in <- d_cn_ind > 0 & d_kr_ind > 0

        # All-risk rate ratios and ratios of attributable shares
        cid_tot <- ifelse(cid == 491, 999, cid)
        tsub <- subset(tot_summary, year == yr & sex_id == 3 & cause_id == cid_tot & measure_id == mid)
        t_cn <- tsub$tot_asr25[tsub$location_id == 6]
        t_jp <- tsub$tot_asr25[tsub$location_id == 67]
        t_kr <- tsub$tot_asr25[tsub$location_id == 68]

        rows[[length(rows) + 1]] <- data.frame(
          year = yr, cause_id = cid, cause_name = cn$cause_name, measure_id = mid, measure_name = cn$measure_name,
          china_asr25 = cn$val_asr25, japan_asr25 = jp$val_asr25, korea_asr25 = kr$val_asr25,
          rr_cn_jp = cn$val_asr25 / jp$val_asr25,
          rr_cn_jp_sh_lo = unname(quantile(d_cn_sh[pos_cj_sh] / d_jp_sh[pos_cj_sh], 0.025)),
          rr_cn_jp_sh_hi = unname(quantile(d_cn_sh[pos_cj_sh] / d_jp_sh[pos_cj_sh], 0.975)),
          rr_cn_jp_ind_lo = unname(quantile(d_cn_ind[pos_cj_in] / d_jp_ind[pos_cj_in], 0.025)),
          rr_cn_jp_ind_hi = unname(quantile(d_cn_ind[pos_cj_in] / d_jp_ind[pos_cj_in], 0.975)),
          diff_cn_jp_ind_lo = unname(quantile(d_cn_ind - d_jp_ind, 0.025)),
          diff_cn_jp_ind_hi = unname(quantile(d_cn_ind - d_jp_ind, 0.975)),
          prob_cn_gt_jp_ind = mean(d_cn_ind > d_jp_ind),
          rr_cn_kr = cn$val_asr25 / kr$val_asr25,
          rr_cn_kr_sh_lo = unname(quantile(d_cn_sh[pos_ck_sh] / d_kr_sh[pos_ck_sh], 0.025)),
          rr_cn_kr_sh_hi = unname(quantile(d_cn_sh[pos_ck_sh] / d_kr_sh[pos_ck_sh], 0.975)),
          rr_cn_kr_ind_lo = unname(quantile(d_cn_ind[pos_ck_in] / d_kr_ind[pos_ck_in], 0.025)),
          rr_cn_kr_ind_hi = unname(quantile(d_cn_ind[pos_ck_in] / d_kr_ind[pos_ck_in], 0.975)),
          diff_cn_kr_ind_lo = unname(quantile(d_cn_ind - d_kr_ind, 0.025)),
          diff_cn_kr_ind_hi = unname(quantile(d_cn_ind - d_kr_ind, 0.975)),
          prob_cn_gt_kr_ind = mean(d_cn_ind > d_kr_ind),
          tot_rr_cn_jp = t_cn / t_jp,
          tot_rr_cn_kr = t_cn / t_kr,
          paf_ratio_cn_jp = (cn$val_asr25 / t_cn) / (jp$val_asr25 / t_jp),
          paf_ratio_cn_kr = (cn$val_asr25 / t_cn) / (kr$val_asr25 / t_kr)
        )
      }
    }
  }
  do.call(rbind, rows)
}
rr_tab <- compute_rr_table()
write_table(rr_tab, 'Cross_country_rate_ratios_MC.csv')
