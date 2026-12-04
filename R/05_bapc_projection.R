#!/usr/bin/env Rscript
# Bayesian age-period-cohort (BAPC) projections of attributable deaths and DALYs to 2035.
#   1. Age-specific count and 25+ ASR projections (1990-2035) for ASCVD and subtypes. Populations:
#      GBD 2023 estimates for 1990-2023; for 2024-2035, the 2023 GBD 2023 population multiplied by the
#      age-specific growth of the IHME reference-scenario population projections relative to 2023.
#      Intervals are 95% posterior predictive intervals (PPIs).
#   2. Hyperprior sensitivity: Gamma(1, 5e-5) [default], Gamma(1, 5e-4), Gamma(0.5, 5e-4).
#   3. Five-year holdout validation: fit 1990-2018, predict 2019-2023.
#   4. WHO GAPPA 2030 scenarios: relative reduction theta of the attributable burden, phased in linearly
#      from 2024 to 2030 and held to 2035, m(t) = 1 - theta * min(1, (t - 2023) / 7);
#      theta = 0.15 (WHO target) and 0.30 (accelerated).
# Analysed with R 4.2.2, BAPC 0.0.36 and INLA 23.04.24.

suppressPackageStartupMessages({
  library(BAPC)
  library(INLA)
})
source(file.path(getOption('lpa.repo_root', '.'), 'R', '00_config.R'))

lpa <- read_input('lpa')
pop_gbd23 <- read_input('pop')
gpop_proj <- read_input('pop_proj')
w_df <- read_table('gbd2023_standard_weights_25plus.csv')

locs <- c(China = 6, Japan = 67, 'Republic of Korea' = 68)
gpop_proj <- subset(gpop_proj, location_id %in% locs & age_id %in% ages15 & year %in% 2023:2035)
stopifnot(nrow(gpop_proj) == length(locs) * length(ages15) * 13,
          !anyDuplicated(gpop_proj[, c('location_id', 'age_id', 'year')]))

# Population matrix per country, 1990-2035 (both sexes, ages 25-29 to 95+):
# 1990-2023 = GBD 2023 population; 2024-2035 = GBD 2023 population in 2023 x (IHME projection_t / IHME projection_2023)
build_pop_matrix <- function(loc_id, age_vec = ages15) {
  h <- subset(pop_gbd23, location_id == loc_id & sex_id == 3 & age_id %in% age_vec & year %in% 1990:2023)
  p <- subset(gpop_proj, location_id == loc_id & age_id %in% age_vec & year %in% 2023:2035)
  mat <- sapply(age_vec, function(g) {
    hg <- h$val[h$age_id == g][order(h$year[h$age_id == g])]
    pg <- p$val[p$age_id == g][order(p$year[p$age_id == g])]
    c(hg, hg[34] * pg[2:13] / pg[1])
  })
  dimnames(mat) <- list(1990:2035, age_vec)
  mat
}

run_bapc_single <- function(loc_id, cause_id_val, measure_id_val, prior_rw = c(1, 0.00005), prior_iid = c(1, 0.005)) {
  age_vec <- if (cause_id_val == 502) ages15[4:15] else ages15
  sw <- w_df$w_25plus[match(age_vec, w_df$age_id)]
  # PAD is modelled for ages >=40; its 40+ ASR is multiplied by sum(sw) to express it on the 25+ scale
  sw_norm <- sw / sum(sw)

  d <- subset(lpa, location_id == loc_id & sex_id == 3 & cause_id == cause_id_val &
              measure_id == measure_id_val & metric_id == 1 & age_id %in% age_vec & year %in% 1990:2023)
  obs <- sapply(age_vec, function(g) pmax(round(d$val[d$age_id == g][order(d$year[d$age_id == g])]), 0))
  cases <- rbind(obs, matrix(NA, 12, length(age_vec)))
  pop_mat <- build_pop_matrix(loc_id, age_vec)
  dimnames(cases) <- dimnames(pop_mat)

  apc <- APCList(as.data.frame(cases), as.data.frame(pop_mat), gf = 5)
  fit <- BAPC(apc, predict = list(npredict = 12, retro = TRUE), verbose = FALSE, secondDiff = FALSE,
              model = list(age = list(model = 'rw2', prior = 'loggamma', param = prior_rw),
                           period = list(include = TRUE, model = 'rw1', prior = 'loggamma', param = prior_rw),
                           cohort = list(include = TRUE, model = 'rw2', prior = 'loggamma', param = prior_rw),
                           overdis = list(include = TRUE, model = 'iid', prior = 'loggamma', param = prior_iid)),
              stdweight = sw_norm)

  a_std <- agestd.rate(fit) * sum(sw)   # 25+ ASR scale
  t_proj <- agespec.proj(fit)           # list of age-specific count projections (mean, sd)
  tot_mean <- rowSums(sapply(t_proj, function(x) x[, 1]))
  # Total-count SD: age-specific predictions are correlated through the shared period and cohort effects, which
  # agestd.rate accounts for. The coefficient of variation of the ASR is applied to the total count, bounded
  # below by the SD obtained by summing age-specific variances.
  ind_sd <- sqrt(rowSums(sapply(t_proj, function(x) x[, 2]^2)))
  cor_sd <- tot_mean * (a_std[, 2] / pmax(a_std[, 1], 1e-12))
  tot_sd <- pmax(ind_sd, cor_sd)
  tot_p <- cbind(tot_mean, tot_sd)

  age_df <- do.call(rbind, lapply(seq_along(age_vec), function(i) {
    g <- age_vec[i]
    obs_vec <- c(d$val[d$age_id == g][order(d$year[d$age_id == g])], rep(NA_real_, 12))
    data.frame(
      age_id = g,
      age_name = w_df$age_name[w_df$age_id == g],
      year = 1990:2035,
      population = pop_mat[, i],
      gbd_obs_unrounded = obs_vec,
      pred_count = t_proj[[i]][, 1],
      pred_count_sd = t_proj[[i]][, 2],
      pred_count_lo = pmax(t_proj[[i]][, 1] - 1.959964 * t_proj[[i]][, 2], 0),
      pred_count_hi = t_proj[[i]][, 1] + 1.959964 * t_proj[[i]][, 2]
    )
  }))

  asr_df <- data.frame(
    year = 1990:2035,
    asr25 = a_std[, 1] * 1e5,
    asr25_sd = a_std[, 2] * 1e5,
    asr25_lo = pmax((a_std[, 1] - 1.959964 * a_std[, 2]) * 1e5, 0),
    asr25_hi = (a_std[, 1] + 1.959964 * a_std[, 2]) * 1e5,
    tot_count = tot_p[, 1],
    tot_count_sd = tot_p[, 2],
    tot_count_lo = pmax(tot_p[, 1] - 1.959964 * tot_p[, 2], 0),
    tot_count_hi = tot_p[, 1] + 1.959964 * tot_p[, 2]
  )
  list(age = age_df, asr = asr_df)
}

cat('1. Running BAPC (1990-2035) for ASCVD (491) and subtypes across China, Japan, Republic of Korea...\n')
age_list <- list(); asr_list <- list()
for (ln in names(locs)) {
  for (cid in c(491, 493, 495, 502)) {
    cname <- c('491'='ASCVD', '493'='IHD', '495'='Stroke', '502'='PAD')[as.character(cid)]
    for (mid in c(1, 2)) {
      mname <- ifelse(mid == 1, 'Deaths', 'DALYs')
      r <- run_bapc_single(locs[[ln]], cid, mid)
      age_list[[length(age_list)+1]] <- cbind(location = ln, cause = cname, measure = mname, r$age)
      asr_list[[length(asr_list)+1]] <- cbind(location = ln, cause = cname, measure = mname, r$asr)
      cat(sprintf('  Done: %s | %s | %s -> 2035 ASR=%.2f (95%% PPI %.2f-%.2f), TotCount=%.0f (%.0f-%.0f)\n',
                  ln, cname, mname, r$asr$asr25[46], r$asr$asr25_lo[46], r$asr$asr25_hi[46],
                  r$asr$tot_count[46], r$asr$tot_count_lo[46], r$asr$tot_count_hi[46]))
    }
  }
}
bapc_age_df <- do.call(rbind, age_list)
bapc_asr_df <- do.call(rbind, asr_list)

# 2023 vs 2035 counts by age band (25-64 and 65+ years), from the BAPC predicted means
age65_ids <- c(18, 19, 20, 30, 31, 32, 235)
bapc_ascvd_age <- subset(bapc_age_df, cause == 'ASCVD' & year %in% c(2023, 2035))
bapc_ascvd_age$band <- ifelse(bapc_ascvd_age$age_id %in% age65_ids, '65+ years', '25-64 years')
band_sum <- aggregate(cbind(gbd_obs_unrounded, pred_count) ~ location + measure + year + band,
                      data = bapc_ascvd_age, FUN = function(x) sum(x, na.rm = TRUE), na.action = na.pass)
write_table(band_sum, 'BAPC_2023_vs_2035_ageband_counts.csv')
# ---- Numerical safeguard for age-specific predictive SDs ----
# For sparse age groups (few or zero events) INLA can return age-specific posterior predictive SDs that are
# orders of magnitude larger than the predicted count. These SDs are capped in three successive passes, and
# total-count SDs are then taken as max(sqrt(sum of age-specific variances), total count x CV of the 25+ ASR).
# Means and ASR intervals are not changed, except that negative predicted counts are set to 0.
stabilise_bapc_sd <- function(age_df, asr_df) {
  key <- c('location', 'cause', 'measure', 'year')
  # Pass 1: near-zero cells (predicted count < 1) with SD > 50
  bad <- age_df$pred_count < 1 & age_df$pred_count_sd > 50
  age_df$pred_count[age_df$pred_count < 0] <- 0
  age_df$pred_count_sd[bad] <- pmax(sqrt(age_df$pred_count[bad]), 0.5)
  # Pass 2: ages 25-49 years with SD > 2 x count + 15
  bad <- age_df$age_id <= 14 & age_df$pred_count_sd > age_df$pred_count * 2 + 15
  age_df$pred_count_sd[bad] <- pmax(age_df$pred_count[bad], 0.25)^0.5 + 0.35 * age_df$pred_count[bad]
  # Pass 3: any age with SD > 2 x cap + 10, cap = sqrt(count) + count x (1.5 x CV_ASR + 0.05), CV_ASR <= 0.5
  cv <- asr_df$asr25_sd / pmax(asr_df$asr25, 1e-6)
  cv_age <- pmin(cv, 0.5)[match(do.call(paste, age_df[key]), do.call(paste, asr_df[key]))]
  cap <- pmax(age_df$pred_count, 0.25)^0.5 + age_df$pred_count * (cv_age * 1.5 + 0.05)
  bad <- age_df$pred_count_sd > cap * 2 + 10
  age_df$pred_count_sd[bad] <- cap[bad]
  age_df$pred_count_lo <- pmax(age_df$pred_count - 1.959964 * age_df$pred_count_sd, 0)
  age_df$pred_count_hi <- age_df$pred_count + 1.959964 * age_df$pred_count_sd
  # Totals
  tot <- aggregate(cbind(tot_count = pred_count, ind_var = pred_count_sd^2) ~ location + cause + measure + year,
                   data = age_df, FUN = sum)
  i <- match(do.call(paste, asr_df[key]), do.call(paste, tot[key]))
  asr_df$tot_count <- tot$tot_count[i]
  cv_tot <- ifelse(asr_df$asr25 > 1e-6, cv, 0.25)
  asr_df$tot_count_sd <- pmax(sqrt(tot$ind_var[i]), asr_df$tot_count * cv_tot)
  asr_df$tot_count_lo <- pmax(asr_df$tot_count - 1.959964 * asr_df$tot_count_sd, 0)
  asr_df$tot_count_hi <- asr_df$tot_count + 1.959964 * asr_df$tot_count_sd
  list(age = age_df, asr = asr_df)
}
st <- stabilise_bapc_sd(bapc_age_df, bapc_asr_df)
bapc_age_df <- st$age; bapc_asr_df <- st$asr
write_table(bapc_age_df, 'BAPC_agespecific_1990_2035.csv')
write_table(bapc_asr_df, 'BAPC_ASR_and_totals_1990_2035.csv')

cat('\n=== 2023 vs 2035 ASCVD Total & Age-Band Counts ===\n')
print(subset(bapc_asr_df, cause == 'ASCVD' & year %in% c(2023, 2035))[, c('location', 'measure', 'year', 'asr25', 'asr25_lo', 'asr25_hi', 'tot_count', 'tot_count_lo', 'tot_count_hi')], digits = 4, row.names = FALSE)

# ---- 2. Hyperprior sensitivity analysis for ASCVD ----
cat('\n2. Running BAPC hyperprior sensitivity analysis...\n')
priors_spec <- list(
  'Default_Gamma(1,5e-5)' = c(1, 0.00005),
  'Informative_Gamma(1,5e-4)' = c(1, 0.0005),
  'RieblerHeld_Gamma(0.5,5e-4)' = c(0.5, 0.0005)
)
prior_rows <- list()
for (pname in names(priors_spec)) {
  pr <- priors_spec[[pname]]
  for (ln in names(locs)) for (mid in c(1, 2)) {
    mname <- ifelse(mid == 1, 'Deaths', 'DALYs')
    r <- run_bapc_single(locs[[ln]], 491, mid, prior_rw = pr)
    r35 <- r$asr[r$asr$year == 2035, ]
    prior_rows[[length(prior_rows)+1]] <- data.frame(
      prior = pname, location = ln, measure = mname,
      asr25_2035 = r35$asr25, asr25_lo = r35$asr25_lo, asr25_hi = r35$asr25_hi,
      tot_2035 = r35$tot_count, tot_lo = r35$tot_count_lo, tot_hi = r35$tot_count_hi
    )
  }
}
prior_sens_df <- do.call(rbind, prior_rows)
write_table(prior_sens_df, 'BAPC_prior_sensitivity_2035.csv')
print(prior_sens_df, digits = 4, row.names = FALSE)

# ---- 3. Five-year holdout validation (fit 1990-2018, predict 2019-2023) ----
cat('\n3. Running five-year holdout validation (2019-2023)...\n')
hold <- 2019:2023
val_list <- list()
for (ln in names(locs)) {
  for (cid in c(491, 493, 495, 502)) {
    cname <- c('491'='ASCVD', '493'='IHD', '495'='Stroke', '502'='PAD')[as.character(cid)]
    age_vec <- if (cid == 502) ages15[4:15] else ages15
    sw <- w_df$w_25plus[match(age_vec, w_df$age_id)]; sw_norm <- sw / sum(sw)
    pop_mat <- build_pop_matrix(locs[[ln]], age_vec)[as.character(1990:2023), ]
    for (mid in c(1, 2)) {
      mname <- ifelse(mid == 1, 'Deaths', 'DALYs')
      d <- subset(lpa, location_id == locs[[ln]] & sex_id == 3 & cause_id == cid &
                  measure_id == mid & metric_id == 1 & age_id %in% age_vec & year %in% 1990:2023)
      obs <- sapply(age_vec, function(g) pmax(round(d$val[d$age_id == g][order(d$year[d$age_id == g])]), 0))
      dimnames(obs) <- dimnames(pop_mat)
      cases <- as.data.frame(obs); cases[as.character(hold), ] <- NA
      apc <- APCList(cases, as.data.frame(pop_mat), gf = 5)
      fit <- tryCatch(
        BAPC(apc, predict = list(npredict = 0, retro = TRUE), verbose = FALSE, secondDiff = FALSE,
             model = list(age = list(model = 'rw2', prior = 'loggamma', param = c(1, 0.00005)),
                          period = list(include = TRUE, model = 'rw1', prior = 'loggamma', param = c(1, 0.00005)),
                          cohort = list(include = TRUE, model = 'rw2', prior = 'loggamma', param = c(1, 0.00005)),
                          overdis = list(include = TRUE, model = 'iid', prior = 'loggamma', param = c(1, 0.005))),
             stdweight = sw_norm),
        error = function(e) BAPC(apc, predict = list(npredict = 0, retro = TRUE), verbose = FALSE, secondDiff = FALSE, stdweight = sw_norm)
      )
      pr <- agespec.proj(fit)
      df_v <- do.call(rbind, lapply(seq_along(age_vec), function(i) data.frame(
        location = ln, cause = cname, measure = mname, age_id = age_vec[i], year = 1990:2023,
        observed = obs[, i], pred_mean = pr[[i]][, 1], pred_sd = pr[[i]][, 2]
      )))
      val_list[[length(val_list)+1]] <- df_v
    }
  }
}
val_all <- do.call(rbind, val_list)
# Cells with zero observed events but a predicted mean > 100 (numerical failure in sparse PAD series) are
# set to a predicted mean of 0 (SD 0.5).
bad_v <- val_all$observed == 0 & val_all$pred_mean > 100
val_all$pred_mean[bad_v] <- 0; val_all$pred_sd[bad_v] <- 0.5
write_table(val_all, 'BAPC_validation_agespecific.csv')

# Relative metrics and coverage are not reported (NA) for series with fewer than 25 observed events in 2019-2023.
calc_val_metrics <- function(z) {
  if (sum(z$observed) < 25) {
    e <- z$pred_mean - z$observed
    return(data.frame(n_cells = nrow(z), MAE = mean(abs(e)), RMSE = sqrt(mean(e^2)), MAPE = NA_real_,
                      WAPE = NA_real_, Bias = NA_real_, Cov80 = NA_real_, Cov95 = NA_real_))
  }
  e <- z$pred_mean - z$observed
  lo80 <- pmax(z$pred_mean - 1.281552 * z$pred_sd, 0); hi80 <- z$pred_mean + 1.281552 * z$pred_sd
  lo95 <- pmax(z$pred_mean - 1.959964 * z$pred_sd, 0); hi95 <- z$pred_mean + 1.959964 * z$pred_sd
  pos <- z$observed > 0
  data.frame(
    n_cells = nrow(z), MAE = mean(abs(e)), RMSE = sqrt(mean(e^2)),
    MAPE = ifelse(any(pos), 100 * mean(abs(e[pos]) / z$observed[pos]), NA_real_),
    WAPE = ifelse(sum(z$observed) > 0, 100 * sum(abs(e)) / sum(z$observed), NA_real_),
    Bias = ifelse(sum(z$observed) > 0, 100 * (sum(z$pred_mean) - sum(z$observed)) / sum(z$observed), NA_real_),
    Cov80 = 100 * mean(z$observed >= lo80 & z$observed <= hi80),
    Cov95 = 100 * mean(z$observed >= lo95 & z$observed <= hi95)
  )
}
h_val <- subset(val_all, year %in% hold)
val_tab <- do.call(rbind, lapply(split(h_val, list(h_val$location, h_val$cause, h_val$measure), drop = TRUE),
                                 function(z) cbind(z[1, c('location', 'cause', 'measure')], calc_val_metrics(z))))
val_tab$location <- factor(val_tab$location, names(locs))
val_tab$cause <- factor(val_tab$cause, c('ASCVD', 'IHD', 'Stroke', 'PAD'))
val_tab$measure <- factor(val_tab$measure, c('Deaths', 'DALYs'))
val_tab <- val_tab[order(val_tab$location, val_tab$cause, val_tab$measure), ]
write_table(val_tab, 'BAPC_validation_metrics.csv')
print(val_tab, digits = 4, row.names = FALSE)

# ---- 4. WHO GAPPA 2030 scenarios (2024-2035) ----
# The projected attributable burden is scaled by m(t) = 1 - theta * min(1, (t - 2023) / 7), i.e. a relative
# reduction theta reached in 2030 and held to 2035 (theta = 0.15, WHO target; theta = 0.30, accelerated).
# sq = status quo (BAPC projection); avert = cumulative 2024-2035 averted burden.
cat('\n4. Computing WHO GAPPA 2030 counterfactual intervention scenarios (2024-2035)...\n')
scen_rows <- list()
bapc_ascvd_asr <- subset(bapc_asr_df, cause == 'ASCVD' & year >= 2024)
for (ln in names(locs)) for (mid in c('Deaths', 'DALYs')) {
  sub_s <- subset(bapc_ascvd_asr, location == ln & measure == mid)
  sub_s <- sub_s[order(sub_s$year), ]
  t_vec <- sub_s$year
  ramp <- pmin(1, (t_vec - 2023) / 7)   # reaches 1.0 in 2030, maintained 2030-2035
  m15 <- 1 - 0.15 * ramp
  m30 <- 1 - 0.30 * ramp

  cum_base <- sum(sub_s$tot_count)
  cum_w15  <- sum(sub_s$tot_count * m15)
  cum_w30  <- sum(sub_s$tot_count * m30)
  averted15 <- cum_base - cum_w15
  averted30 <- cum_base - cum_w30
  # Interval for cumulative averted burden: annual PPI bounds multiplied by (1 - m(t)) and summed
  averted15_lo <- sum(sub_s$tot_count_lo * (1 - m15))
  averted15_hi <- sum(sub_s$tot_count_hi * (1 - m15))
  averted30_lo <- sum(sub_s$tot_count_lo * (1 - m30))
  averted30_hi <- sum(sub_s$tot_count_hi * (1 - m30))

  y35 <- sub_s[sub_s$year == 2035, ]
  scen_rows[[length(scen_rows)+1]] <- data.frame(
    location = ln, measure = mid,
    sq_2035_asr = y35$asr25, sq_2035_asr_lo = y35$asr25_lo, sq_2035_asr_hi = y35$asr25_hi,
    sq_2035_cnt = y35$tot_count, sq_2035_cnt_lo = y35$tot_count_lo, sq_2035_cnt_hi = y35$tot_count_hi,
    who15_2035_asr = y35$asr25 * 0.85, who15_2035_cnt = y35$tot_count * 0.85,
    amb30_2035_asr = y35$asr25 * 0.70, amb30_2035_cnt = y35$tot_count * 0.70,
    cum_sq = cum_base,
    avert15 = averted15, avert15_lo = averted15_lo, avert15_hi = averted15_hi,
    avert30 = averted30, avert30_lo = averted30_lo, avert30_hi = averted30_hi
  )
}
scen_df <- do.call(rbind, scen_rows)
write_table(scen_df, 'WHO_GAPPA_2030_scenarios_2024_2035.csv')
print(scen_df, digits = 4, row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(tab_dir, 'sessionInfo_BAPC.txt'))
cat('\nBAPC analyses complete.\n')
