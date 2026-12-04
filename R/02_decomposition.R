#!/usr/bin/env Rscript
# Symmetric four-factor Das Gupta decomposition of the 1990-2023 change in attributable deaths and DALYs
# (24 substitution orders), using the risk-deleted rate factorization:
#   B_t = (N_t / 100,000) * sum_{a>=25} s_{at} * r*_{at} * E_{at}
#   r*_{at} = m_{at} * (1 - PAF_{at})   risk-deleted cause-specific rate
#   E_{at}  = PAF_{at} / (1 - PAF_{at}) physical activity exposure term
# N = population aged >=25 years, s = age structure, m = all-risk cause-specific rate,
# PAF = attributable rate / all-risk rate. Factors: population growth (N), population aging (s),
# risk-deleted rate (r*), physical activity exposure (E). Monte Carlo 95% UIs use 1,000 draws.
# Sensitivity analyses: all-etiology factorization (m x PAF), GBD-reported PAF, all-age (0+) population
# shares, 40+ population support for PAD. Sub-periods: 1990-2019 and 2019-2023.

source(file.path(getOption('lpa.repo_root', '.'), 'R', '00_config.R'))
set.seed(SEED)

cat('Loading GBD 2023 inputs for the four-factor decomposition...\n')
lpa <- read_input('lpa')
tot <- read_input('total')
pop <- read_input('pop')

decomp_locs <- c(6, 67, 68, 1, 5, 65)
decomp_loc_names <- c('6'='China', '67'='Japan', '68'='Republic of Korea',
                      '1'='Global', '5'='East Asia', '65'='High-income Asia Pacific')

perms4 <- function(v) {
  if (length(v) == 1) return(list(v))
  res <- list()
  for (i in seq_along(v)) {
    sub_p <- perms4(v[-i])
    for (sp in sub_p) res[[length(res) + 1]] <- c(v[i], sp)
  }
  res
}
orders24 <- perms4(c('s', 'N', 'p', 'r'))
stopifnot(length(orders24) == 24)

burden4 <- function(s, N, p, r) N * sum(s * p * r) / 1e5

decomp4_vec <- function(s0, N0, p0, r0, s1, N1, p1, r1) {
  v0 <- list(s = s0, N = N0, p = p0, r = r0)
  v1 <- list(s = s1, N = N1, p = p1, r = r1)
  eff_mat <- matrix(0, nrow = 24, ncol = 4, dimnames = list(NULL, c('s', 'N', 'p', 'r')))
  for (k in 1:24) {
    cur <- v0
    ord <- orders24[[k]]
    for (f in ord) {
      b_prev <- burden4(cur$s, cur$N, cur$p, cur$r)
      cur[[f]] <- v1[[f]]
      eff_mat[k, f] <- burden4(cur$s, cur$N, cur$p, cur$r) - b_prev
    }
  }
  list(mean = colMeans(eff_mat), min = apply(eff_mat, 2, min), max = apply(eff_mat, 2, max))
}

yrs_keep <- c(1990, 2019, 2023)
pop_sub <- subset(pop, location_id %in% decomp_locs & year %in% yrs_keep & age_id %in% c(ages_under25, ages15))
lpa_sub <- subset(lpa, location_id %in% decomp_locs & year %in% yrs_keep & age_id %in% ages15 & cause_id %in% c(493, 495, 502))
tot_sub <- subset(tot, location_id %in% decomp_locs & year %in% yrs_keep & age_id %in% ages15 & cause_id %in% c(493, 495, 502) & measure_id %in% c(1, 2))

run_decomp_one <- function(loc, sid, cid, mid, yr0 = 1990, yr1 = 2023,
                           factorization = 'risk_deleted',
                           use_reported_paf = FALSE, use_all_ages_pop = FALSE, use_40plus_pad = FALSE,
                           do_mc = FALSE) {
  age_sup <- if (use_40plus_pad && cid == 502) ages12_40plus else ages15
  pop_ages <- if (use_all_ages_pop) c(ages_under25, ages15) else age_sup

  make_pr <- function(paf_vec, m_vec) {
    if (factorization == 'risk_deleted') {
      paf_c <- pmin(paf_vec, 0.95)
      list(p = ifelse(m_vec > 0, paf_c / (1 - paf_c), 0),
           r = m_vec * (1 - paf_c))
    } else {
      list(p = paf_vec, r = m_vec)
    }
  }

  get_yr <- function(yr) {
    p_all <- subset(pop_sub, location_id == loc & sex_id == sid & year == yr & age_id %in% pop_ages)
    N_tot <- sum(p_all$val)
    p_sup <- p_all[match(age_sup, p_all$age_id), ]
    s_vec <- p_sup$val / N_tot

    l_r <- subset(lpa_sub, location_id == loc & sex_id == sid & cause_id == cid & measure_id == mid & metric_id == 3 & year == yr)
    l_p <- subset(lpa_sub, location_id == loc & sex_id == sid & cause_id == cid & measure_id == mid & metric_id == 2 & year == yr)
    t_r <- subset(tot_sub, location_id == loc & sex_id == sid & cause_id == cid & measure_id == mid & metric_id == 3 & year == yr)

    r_attr <- l_r$val[match(age_sup, l_r$age_id)]; r_attr[is.na(r_attr)] <- 0
    r_attr_lo <- l_r$lower[match(age_sup, l_r$age_id)]; r_attr_lo[is.na(r_attr_lo)] <- 0
    r_attr_hi <- l_r$upper[match(age_sup, l_r$age_id)]; r_attr_hi[is.na(r_attr_hi)] <- 0

    r_tot  <- t_r$val[match(age_sup, t_r$age_id)]; r_tot[is.na(r_tot)] <- 0
    r_tot_lo <- t_r$lower[match(age_sup, t_r$age_id)]; r_tot_lo[is.na(r_tot_lo)] <- 0
    r_tot_hi <- t_r$upper[match(age_sup, t_r$age_id)]; r_tot_hi[is.na(r_tot_hi)] <- 0

    p_rep <- l_p$val[match(age_sup, l_p$age_id)]; p_rep[is.na(p_rep)] <- 0
    p_eff <- ifelse(r_tot > 0, r_attr / r_tot, 0)
    paf_use <- if (use_reported_paf) p_rep else p_eff
    pr <- make_pr(paf_use, r_tot)

    list(s = s_vec, N = N_tot, p = pr$p, r = pr$r, m = r_tot, paf = paf_use,
         r_attr = r_attr, r_attr_lo = r_attr_lo, r_attr_hi = r_attr_hi,
         r_tot_lo = r_tot_lo, r_tot_hi = r_tot_hi)
  }

  y0 <- get_yr(yr0); y1 <- get_yr(yr1)
  d4 <- decomp4_vec(y0$s, y0$N, y0$p, y0$r, y1$s, y1$N, y1$p, y1$r)
  b0 <- burden4(y0$s, y0$N, y0$p, y0$r)
  b1 <- burden4(y1$s, y1$N, y1$p, y1$r)
  resid <- abs((b1 - b0) - sum(d4$mean))
  stopifnot(resid < 1e-8)

  ui <- c(s_lo=NA, s_hi=NA, N_lo=NA, N_hi=NA, p_lo=NA, p_hi=NA, r_lo=NA, r_hi=NA, diff_lo=NA, diff_hi=NA)
  if (do_mc) {
    B <- 1000
    mc_mat <- matrix(0, nrow = B, ncol = 5)
    for (b in 1:B) {
      z_paf_shared <- rnorm(1)
      z_tot_0 <- rnorm(1); z_tot_1 <- rnorm(1)
      ra0 <- numeric(length(age_sup)); ra1 <- numeric(length(age_sup))
      rt0 <- numeric(length(age_sup)); rt1 <- numeric(length(age_sup))
      for (j in seq_along(age_sup)) {
        if (y0$m[j] > 0) {
          rt0[j] <- pmax(r_splitnorm(1, y0$m[j], y0$r_tot_lo[j], y0$r_tot_hi[j], sqrt(0.6)*z_tot_0 + sqrt(0.4)*rnorm(1)), 1e-8)
          rt1[j] <- pmax(r_splitnorm(1, y1$m[j], y1$r_tot_lo[j], y1$r_tot_hi[j], sqrt(0.6)*z_tot_1 + sqrt(0.4)*rnorm(1)), 1e-8)
          z_a0 <- sqrt(0.8)*z_paf_shared + sqrt(0.2)*rnorm(1)
          z_a1 <- sqrt(0.8)*z_paf_shared + sqrt(0.2)*rnorm(1)
          ra0[j] <- r_splitnorm(1, y0$r_attr[j], y0$r_attr_lo[j], y0$r_attr_hi[j], z_a0)
          ra1[j] <- r_splitnorm(1, y1$r_attr[j], y1$r_attr_lo[j], y1$r_attr_hi[j], z_a1)
        }
      }
      paf0_b <- ifelse(rt0 > 0, pmin(ra0 / rt0, 0.90), 0)
      paf1_b <- ifelse(rt1 > 0, pmin(ra1 / rt1, 0.90), 0)
      pr0_b <- make_pr(paf0_b, rt0)
      pr1_b <- make_pr(paf1_b, rt1)
      res_b <- decomp4_vec(y0$s, y0$N, pr0_b$p, pr0_b$r, y1$s, y1$N, pr1_b$p, pr1_b$r)$mean
      mc_mat[b, 1:4] <- res_b
      mc_mat[b, 5] <- sum(res_b)
    }
    ui <- c(
      s_lo = unname(quantile(mc_mat[,1], 0.025)), s_hi = unname(quantile(mc_mat[,1], 0.975)),
      N_lo = unname(quantile(mc_mat[,2], 0.025)), N_hi = unname(quantile(mc_mat[,2], 0.975)),
      p_lo = unname(quantile(mc_mat[,3], 0.025)), p_hi = unname(quantile(mc_mat[,3], 0.975)),
      r_lo = unname(quantile(mc_mat[,4], 0.025)), r_hi = unname(quantile(mc_mat[,4], 0.975)),
      diff_lo = unname(quantile(mc_mat[,5], 0.025)), diff_hi = unname(quantile(mc_mat[,5], 0.975))
    )
  }

  data.frame(
    location_id = loc, location_name = decomp_loc_names[as.character(loc)],
    sex_id = sid, cause_id = cid, measure_id = mid,
    year_start = yr0, year_end = yr1,
    num_1990 = b0, num_2023 = b1, net_change = b1 - b0,
    aging = d4$mean['s'], pop_growth = d4$mean['N'],
    paf_change = d4$mean['p'], base_rate_change = d4$mean['r'],
    epi_total = d4$mean['p'] + d4$mean['r'],
    aging_min24 = d4$min['s'], aging_max24 = d4$max['s'],
    paf_min24 = d4$min['p'], paf_max24 = d4$max['p'],
    base_min24 = d4$min['r'], base_max24 = d4$max['r'],
    t(ui)
  )
}

# ---- 1. Primary 1990-2023 decomposition (MC 95% UIs for both sexes in the three countries) ----
cat('Computing primary 1990-2023 risk-deleted 4-factor decomposition...\n')
decomp_rows <- list()
for (loc in decomp_locs) {
  sids <- if (loc %in% core_locs) c(3, 1, 2) else 3
  for (sid in sids) for (mid in c(1, 2)) {
    do_mc_flag <- (loc %in% core_locs && sid == 3)
    sub_list <- lapply(c(493, 495, 502), function(cid) {
      run_decomp_one(loc, sid, cid, mid, yr0 = 1990, yr1 = 2023, factorization = 'risk_deleted', do_mc = do_mc_flag)
    })
    sub_df <- do.call(rbind, sub_list)
    ascvd_row <- sub_df[1, ]
    ascvd_row$cause_id <- 491
    sum_cols <- c('num_1990', 'num_2023', 'net_change', 'aging', 'pop_growth', 'paf_change', 'base_rate_change',
                  'epi_total', 'aging_min24', 'aging_max24', 'paf_min24', 'paf_max24', 'base_min24', 'base_max24',
                  's_lo', 's_hi', 'N_lo', 'N_hi', 'p_lo', 'p_hi', 'r_lo', 'r_hi', 'diff_lo', 'diff_hi')
    ascvd_row[, sum_cols] <- as.list(colSums(sub_df[, sum_cols]))
    decomp_rows[[length(decomp_rows) + 1]] <- rbind(ascvd_row, sub_df)
  }
}
decomp4_all <- do.call(rbind, decomp_rows)
decomp4_all$cause_name <- c('491'='ASCVD (total)', '493'='Ischemic heart disease',
                            '495'='Ischemic stroke', '502'='Lower extremity PAD')[as.character(decomp4_all$cause_id)]
decomp4_all$measure_name <- ifelse(decomp4_all$measure_id == 1, 'Deaths', 'DALYs')
decomp4_all$sex_name <- c('1'='Male', '2'='Female', '3'='Both')[as.character(decomp4_all$sex_id)]
# Contributions as a share of the net change (%) and of the 1990 burden (%)
decomp4_all$aging_pct <- 100 * decomp4_all$aging / decomp4_all$net_change
decomp4_all$pop_growth_pct <- 100 * decomp4_all$pop_growth / decomp4_all$net_change
decomp4_all$paf_change_pct <- 100 * decomp4_all$paf_change / decomp4_all$net_change
decomp4_all$base_rate_change_pct <- 100 * decomp4_all$base_rate_change / decomp4_all$net_change

decomp4_all$net_rel1990_pct <- 100 * decomp4_all$net_change / decomp4_all$num_1990
decomp4_all$aging_rel1990_pct <- 100 * decomp4_all$aging / decomp4_all$num_1990
decomp4_all$pop_rel1990_pct <- 100 * decomp4_all$pop_growth / decomp4_all$num_1990
decomp4_all$paf_rel1990_pct <- 100 * decomp4_all$paf_change / decomp4_all$num_1990
decomp4_all$rate_rel1990_pct <- 100 * decomp4_all$base_rate_change / decomp4_all$num_1990

write_table(decomp4_all, 'decomposition_4factor_1990_2023.csv')

cat('\n=== Primary Risk-Deleted 4-Factor Decomposition (Both sexes, China/Japan/Korea) ===\n')
print(subset(decomp4_all, location_id %in% core_locs & sex_id == 3)[, c('location_name', 'cause_name', 'measure_name', 'net_change', 'pop_growth', 'aging', 'base_rate_change', 'paf_change')], digits = 2, row.names = FALSE)

# ---- 2. Sensitivity specifications ----
cat('\nComputing decomposition sensitivities (including All-etiology vs Risk-deleted comparison)...\n')
sens_rows <- list()
for (loc in core_locs) for (mid in c(1, 2)) {
  for (mode in c('all_etiology_m_PAF', 'reported_PAF', 'all_ages_pop', 'pad_40plus')) {
    sub_l <- lapply(c(493, 495, 502), function(cid) {
      run_decomp_one(loc, 3, cid, mid,
                     factorization    = ifelse(mode == 'all_etiology_m_PAF', 'all_etiology', 'risk_deleted'),
                     use_reported_paf = (mode == 'reported_PAF'),
                     use_all_ages_pop = (mode == 'all_ages_pop'),
                     use_40plus_pad   = (mode == 'pad_40plus'))
    })
    sdf <- do.call(rbind, sub_l)
    arow <- sdf[1, ]; arow$cause_id <- 491
    sc <- c('num_1990', 'num_2023', 'net_change', 'aging', 'pop_growth', 'paf_change', 'base_rate_change', 'epi_total')
    arow[, sc] <- as.list(colSums(sdf[, sc]))
    comb <- rbind(arow[, c('location_id', 'location_name', 'cause_id', 'measure_id', sc)],
                  sdf[, c('location_id', 'location_name', 'cause_id', 'measure_id', sc)])
    comb$sensitivity <- mode
    sens_rows[[length(sens_rows) + 1]] <- comb
  }
}
decomp_sens_df <- do.call(rbind, sens_rows)
write_table(decomp_sens_df, 'decomposition_4factor_sensitivities.csv')

cat('\n=== Comparison: Risk-Deleted (Main) vs All-Etiology (Sensitivity) for ASCVD Total ===\n')
print(subset(decomp_sens_df, sensitivity == 'all_etiology_m_PAF' & cause_id == 491)[, c('location_name', 'measure_id', 'net_change', 'pop_growth', 'aging', 'base_rate_change', 'paf_change')], digits = 2, row.names = FALSE)

# ---- 3. Sub-period decompositions: 1990-2019 and 2019-2023 ----
cat('\nComputing sub-period decompositions (1990-2019 vs 2019-2023)...\n')
per_rows <- list()
for (loc in core_locs) for (mid in c(1, 2)) {
  for (pr_pair in list(c(1990, 2019), c(2019, 2023))) {
    sub_p <- lapply(c(493, 495, 502), function(cid) {
      run_decomp_one(loc, 3, cid, mid, yr0 = pr_pair[1], yr1 = pr_pair[2], factorization = 'risk_deleted')
    })
    pdf_s <- do.call(rbind, sub_p)
    arow <- pdf_s[1, ]; arow$cause_id <- 491
    sc <- c('num_1990', 'num_2023', 'net_change', 'aging', 'pop_growth', 'paf_change', 'base_rate_change', 'epi_total')
    arow[, sc] <- as.list(colSums(pdf_s[, sc]))
    comb_p <- rbind(arow[, c('location_id', 'location_name', 'cause_id', 'measure_id', 'year_start', 'year_end', sc)],
                    pdf_s[, c('location_id', 'location_name', 'cause_id', 'measure_id', 'year_start', 'year_end', sc)])
    per_rows[[length(per_rows) + 1]] <- comb_p
  }
}
decomp_period_df <- do.call(rbind, per_rows)
decomp_period_df$cause_name <- c('491'='ASCVD (total)', '493'='Ischemic heart disease',
                                 '495'='Ischemic stroke', '502'='Lower extremity PAD')[as.character(decomp_period_df$cause_id)]
decomp_period_df$measure_name <- ifelse(decomp_period_df$measure_id == 1, 'Deaths', 'DALYs')
write_table(decomp_period_df, 'decomposition_4factor_periods_1990_2019_2023.csv')

cat('\n=== Sub-period Decomposition (1990-2019 vs 2019-2023, ASCVD Total) ===\n')
print(subset(decomp_period_df, cause_id == 491)[, c('location_name', 'measure_name', 'year_start', 'year_end', 'net_change', 'pop_growth', 'aging', 'base_rate_change', 'paf_change')], digits = 2, row.names = FALSE)
cat('Decomposition complete.\n')
