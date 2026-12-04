#!/usr/bin/env Rscript
# Sex differences by age (2023) and the both-sex age-standardized rate in the Republic of Korea.
#   1. Sustained sex-age crossover: the youngest age >=40 years from which the female attributable rate
#      exceeds the male rate in every older age group (linear interpolation between age-group midpoints).
#      Monte Carlo distribution (2,000 draws) with a relative-risk component shared by both sexes and a
#      sex-specific component shared across age groups.
#   2. Republic of Korea: age-specific female population shares and sex-specific rates showing why the
#      both-sex age-standardized death rate can exceed both sex-specific rates (Simpson's paradox).

source(file.path(getOption('lpa.repo_root', '.'), 'R', '00_config.R'))
set.seed(SEED)

lpa <- read_input('lpa')
pop <- read_input('pop')
w_df <- read_table('gbd2023_standard_weights_25plus.csv')

# ---- 1. Sustained sex-age crossover (>=40 years) ----
mid_age <- c(seq(27.5, 92.5, 5), 97.5)
idx40 <- which(ages15 %in% c(13:20, 30:32, 235))   # 40-44 ... 95+
sustained_cross <- function(diff) {
  d <- diff[idx40]; a <- mid_age[idx40]
  if (d[length(d)] <= 0) return(list(age = NA_real_, grp = NA_integer_))      # female never ends above male
  last_neg <- max(c(0, which(d <= 0)))
  if (last_neg == 0) return(list(age = a[1], grp = idx40[1]))                # female above male at all ages >=40
  d0 <- d[last_neg]; d1 <- d[last_neg + 1]
  list(age = a[last_neg] + (0 - d0) / (d1 - d0) * 5, grp = idx40[last_neg + 1])
}
B <- 2000
rows <- list()
for (loc in c(6, 67, 68)) for (mid in c(1, 2)) {
  mn <- ifelse(mid == 1, 'Deaths', 'DALYs')
  g <- function(sx) { d <- subset(lpa, location_id == loc & year == 2023 & cause_id == 491 & measure_id == mid & metric_id == 3 & sex_id == sx & age_id %in% ages15); d[match(ages15, d$age_id), ] }
  f <- g(2); m <- g(1)
  pt_x <- sustained_cross(f$val - m$val)
  draws <- numeric(B)
  for (b in 1:B) {
    z_rr <- rnorm(1); z_f <- rnorm(1); z_m <- rnorm(1)       # shared RR (both sexes), sex-specific shared (all ages)
    zf <- sqrt(0.5) * z_rr + sqrt(0.3) * z_f + sqrt(0.2) * rnorm(15)
    zm <- sqrt(0.5) * z_rr + sqrt(0.3) * z_m + sqrt(0.2) * rnorm(15)
    rf <- r_splitnorm(15, f$val, f$lower, f$upper, zf); rm <- r_splitnorm(15, m$val, m$lower, m$upper, zm)
    draws[b] <- sustained_cross(rf - rm)$age
  }
  q <- quantile(draws, c(0.025, 0.25, 0.5, 0.75, 0.975), na.rm = TRUE)
  rows[[length(rows) + 1]] <- data.frame(
    location = core_names[as.character(loc)], measure = mn,
    first_age_group_40plus = ifelse(is.na(pt_x$grp), 'None', age_names15[pt_x$grp]),
    crossover_age_pt = pt_x$age, pct_draws_crossing = 100 * mean(!is.na(draws)),
    crossover_mc_med = q[3], crossover_mc_iqr_lo = q[2], crossover_mc_iqr_hi = q[4],
    crossover_mc_95_lo = q[1], crossover_mc_95_hi = q[5])
}
cx <- do.call(rbind, rows)
write_table(cx, 'sex_age_crossover_40plus_MC.csv')
print(cx, digits = 3, row.names = FALSE)

# ---- 2. Simpson's paradox in the Republic of Korea (deaths, 1990 and 2023) ----
kr_simp <- list()
for (yr in c(1990, 2023)) {
  pf <- subset(pop, location_id == 68 & year == yr & sex_id == 2 & age_id %in% ages15)
  pb <- subset(pop, location_id == 68 & year == yr & sex_id == 3 & age_id %in% ages15)
  rf <- subset(lpa, location_id == 68 & year == yr & cause_id == 491 & measure_id == 1 & metric_id == 3 & sex_id == 2 & age_id %in% ages15)
  rm_d <- subset(lpa, location_id == 68 & year == yr & cause_id == 491 & measure_id == 1 & metric_id == 3 & sex_id == 1 & age_id %in% ages15)
  rb <- subset(lpa, location_id == 68 & year == yr & cause_id == 491 & measure_id == 1 & metric_id == 3 & sex_id == 3 & age_id %in% ages15)
  pf <- pf[match(ages15, pf$age_id), ]; pb <- pb[match(ages15, pb$age_id), ]
  rf <- rf[match(ages15, rf$age_id), ]; rm_d <- rm_d[match(ages15, rm_d$age_id), ]; rb <- rb[match(ages15, rb$age_id), ]
  p_fem_share <- pf$val / pb$val
  kr_simp[[length(kr_simp)+1]] <- data.frame(
    year = yr, age_name = w_df$age_name, w_25plus = w_df$w_25plus,
    female_pop_share = p_fem_share,
    rate_male = rm_d$val, rate_female = rf$val, rate_both_gbd = rb$val,
    rate_both_exact = p_fem_share * rf$val + (1 - p_fem_share) * rm_d$val
  )
}
kr_simp_df <- do.call(rbind, kr_simp)
write_table(kr_simp_df, 'Korea_Simpsons_paradox_by_age.csv')
