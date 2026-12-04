#!/usr/bin/env Rscript
# Joinpoint (log-linear segmented) regression of 25+ age-standardized rates, 1990-2023.
#   - Primary model: number of joinpoints (0-5) selected by BIC (segmented::selgmented).
#   - APC per segment and AAPC over 1990-2023; the AAPC variance uses the full covariance of segment slopes.
#   - Sensitivity: score-test selection (alpha = 0.05), fixed K = 0-3 joinpoints, and OLS window-endpoint
#     analyses with t-based 95% CIs.
#   - Joinpoint analysis of the 25+ age-standardized SEV.

suppressPackageStartupMessages(library(segmented))
source(file.path(getOption('lpa.repo_root', '.'), 'R', '00_config.R'))

# Input series are rebuilt at full precision from the GBD inputs: BIC selection of the number of joinpoints
# is sensitive to differences of the order of 1e-13 in the series (e.g. after a round trip through CSV).
w_df <- read_table('gbd2023_standard_weights_25plus.csv')
S_25plus <- sum(w_df$W_allage_gbd2023)
w_df$w_25plus <- w_df$W_allage_gbd2023 / S_25plus
lpa <- read_input('lpa')
asr_summary <- subset(lpa, age_id == 27 & metric_id == 3 & location_id %in% core_locs & sex_id == 3 & cause_id == 491)
asr_summary$val_asr25 <- asr_summary$val / S_25plus
sev <- read_input('sev')
sev15 <- subset(sev, age_id %in% ages15)
sev15$w25 <- w_df$w_25plus[match(sev15$age_id, w_df$age_id)]
sev_full <- aggregate(cbind(sev_asr25 = val * w25) ~ location_id + location_name + sex_id + sex_name + year,
                      data = sev15, FUN = sum)

fit_jp_exact <- function(year, y, fixed_k = NULL, sel_type = 'bic', kmax = 5) {
  df <- data.frame(year = year, ly = log(y))
  o <- lm(ly ~ year, data = df)
  if (!is.null(fixed_k)) {
    if (fixed_k == 0) {
      s <- o
    } else {
      psi_init <- quantile(year, probs = seq(1, fixed_k) / (fixed_k + 1))
      s <- tryCatch(suppressWarnings(segmented(o, seg.Z = ~year, psi = as.numeric(psi_init))),
                    error = function(e) NULL)
      if (is.null(s)) return(NULL)
    }
  } else {
    s <- suppressWarnings(selgmented(o, seg.Z = ~year, Kmax = kmax, type = sel_type, msg = FALSE, return.fit = TRUE))
  }

  pct <- function(b) 100 * (exp(b) - 1)
  if (inherits(s, 'segmented') && !is.null(s$psi) && nrow(s$psi) >= 1) {
    K <- nrow(s$psi)
    psi_est <- sort(s$psi[, 2])
    brk <- c(min(year), round(psi_est), max(year))
    # Ensure strictly increasing integer breaks
    if (any(diff(brk) <= 0)) brk <- c(min(year), sort(as.integer(psi_est)), max(year))
    # Segment slopes (K+1 segments) and their covariance matrix from vcov(s).
    # In `segmented`, coefs are: (Intercept), year, U1.year, U2.year, ..., UK.year, psi1.year, ...
    # The log-scale slope of segment j (1..K+1) is sum_{m=1}^{j} coef_slope[m].
    nms <- names(coef(s))
    idx_sl <- c(which(nms == 'year'), grep('^U[0-9]+\\.year$', nms))
    L_sl <- matrix(0, nrow = K + 1, ncol = length(idx_sl))
    L_sl[lower.tri(L_sl, diag = TRUE)] <- 1
    b_seg <- as.numeric(L_sl %*% coef(s)[idx_sl])
    V_full <- vcov(s)[idx_sl, idx_sl, drop = FALSE]
    V_seg <- L_sl %*% V_full %*% t(L_sl)
    se_seg <- sqrt(diag(V_seg))

    len <- diff(brk); w_len <- len / sum(len)
    # Log-scale AAPC: length-weighted mean of segment slopes; variance includes between-segment covariances.
    mu_aapc <- sum(w_len * b_seg)
    se_aapc <- sqrt(as.numeric(t(w_len) %*% V_seg %*% w_len))
    fit_vals <- exp(fitted(s))
  } else {
    brk <- range(year)
    b_seg <- unname(coef(o)[2])
    se_seg <- sqrt(vcov(o)[2, 2])
    mu_aapc <- b_seg
    se_aapc <- se_seg
    fit_vals <- exp(fitted(o))
  }
  seg_df <- data.frame(
    start = brk[-length(brk)], end = brk[-1],
    APC = pct(b_seg),
    APC_low = pct(b_seg - 1.959964 * se_seg),
    APC_up  = pct(b_seg + 1.959964 * se_seg),
    p = 2 * (1 - pnorm(abs(b_seg / se_seg)))
  )
  aapc_df <- data.frame(
    n_joinpoints = length(brk) - 2,
    AAPC = pct(mu_aapc),
    AAPC_low = pct(mu_aapc - 1.959964 * se_aapc),
    AAPC_up  = pct(mu_aapc + 1.959964 * se_aapc),
    p = 2 * (1 - pnorm(abs(mu_aapc / se_aapc)))
  )
  list(segments = seg_df, aapc = aapc_df, fitted = data.frame(year = year, fitted = fit_vals, observed = y))
}

jp_segs <- list(); jp_aapcs <- list(); jp_fits <- list(); jp_sens <- list()
for (loc in core_locs) {
  ln <- core_names[as.character(loc)]
  for (mid in c(1, 2)) {
    mn <- ifelse(mid == 1, 'Deaths', 'DALYs')
    d_sub <- subset(asr_summary, location_id == loc & sex_id == 3 & cause_id == 491 & measure_id == mid)
    d_sub <- d_sub[order(d_sub$year), ]
    # Primary: BIC selection of 0-5 joinpoints
    j_bic <- fit_jp_exact(d_sub$year, d_sub$val_asr25, sel_type = 'bic', kmax = 5)
    jp_segs[[length(jp_segs) + 1]] <- cbind(location = ln, measure = mn, method = 'BIC_primary', j_bic$segments)
    jp_aapcs[[length(jp_aapcs) + 1]] <- cbind(location = ln, measure = mn, method = 'BIC_primary', j_bic$aapc)
    jp_fits[[length(jp_fits) + 1]] <- cbind(location = ln, measure = mn, j_bic$fitted)

    # Sensitivity: sequential score-test selection (alpha = 0.05)
    j_score <- tryCatch(fit_jp_exact(d_sub$year, d_sub$val_asr25, sel_type = 'score', kmax = 5), error = function(e) NULL)
    if (!is.null(j_score)) {
      jp_sens[[length(jp_sens) + 1]] <- cbind(location = ln, measure = mn, spec = 'Score_test_alpha0.05',
                                              j_score$aapc, last_seg_start = tail(j_score$segments$start, 1),
                                              last_APC = tail(j_score$segments$APC, 1),
                                              last_APC_low = tail(j_score$segments$APC_low, 1),
                                              last_APC_up = tail(j_score$segments$APC_up, 1))
    }
    # Sensitivity: fixed K = 0, 1, 2, 3 joinpoints
    for (fk in 0:3) {
      jk <- fit_jp_exact(d_sub$year, d_sub$val_asr25, fixed_k = fk)
      if (!is.null(jk)) {
        jp_sens[[length(jp_sens) + 1]] <- cbind(location = ln, measure = mn, spec = paste0('Fixed_K=', fk),
                                                jk$aapc, last_seg_start = tail(jk$segments$start, 1),
                                                last_APC = tail(jk$segments$APC, 1),
                                                last_APC_low = tail(jk$segments$APC_low, 1),
                                                last_APC_up = tail(jk$segments$APC_up, 1))
      }
    }
  }
}
jp_seg_df <- do.call(rbind, jp_segs)
jp_aapc_df <- do.call(rbind, jp_aapcs)
jp_fit_df <- do.call(rbind, jp_fits)
jp_sens_df <- do.call(rbind, jp_sens)

# Window-endpoint sensitivity (OLS log-linear APC; t-based 95% CI with n - 2 df)
calc_ols_apc <- function(yr, val, y1, y2) {
  s <- yr >= y1 & yr <= y2
  m <- lm(log(val[s]) ~ yr[s])
  b <- unname(coef(m)[2]); se <- sqrt(vcov(m)[2, 2]); df <- sum(s) - 2
  tq <- qt(0.975, df)
  data.frame(window = paste0(y1, '-', y2), n_yrs = sum(s),
             APC = 100 * (exp(b) - 1), APC_low = 100 * (exp(b - tq * se) - 1), APC_up = 100 * (exp(b + tq * se) - 1),
             p = 2 * pt(abs(b / se), df = df, lower.tail = FALSE))
}
ep_rows <- list()
for (mid in c(1, 2)) {
  mn <- ifelse(mid == 1, 'Deaths', 'DALYs')
  get_series <- function(loc) {
    d <- subset(asr_summary, location_id == loc & sex_id == 3 & cause_id == 491 & measure_id == mid)
    d <- d[order(d$year), ]; list(yr = d$year, val = d$val_asr25)
  }
  d <- get_series(6)
  for (w in list(c(2009, 2016), c(2008, 2016), c(2010, 2016), c(2009, 2015), c(2009, 2017)))
    ep_rows[[length(ep_rows) + 1]] <- cbind(location = 'China', measure = mn, calc_ols_apc(d$yr, d$val, w[1], w[2]))
  for (loc in c(67, 68)) {
    d <- get_series(loc)
    for (w in list(c(2020, 2023), c(2019, 2023), c(2018, 2023), c(2019, 2022)))
      ep_rows[[length(ep_rows) + 1]] <- cbind(location = core_names[as.character(loc)], measure = mn, calc_ols_apc(d$yr, d$val, w[1], w[2]))
  }
}
ep_df <- do.call(rbind, ep_rows)
stopifnot(all((ep_df$p < 0.05) == (ep_df$APC_low > 0 | ep_df$APC_up < 0)))

write_table(jp_seg_df, 'joinpoint_segments.csv')
write_table(jp_aapc_df, 'joinpoint_aapc.csv')
write_table(jp_fit_df, 'joinpoint_fitted.csv')
write_table(jp_sens_df, 'joinpoint_fixedK_score_sensitivity.csv')
write_table(ep_df, 'joinpoint_endpoint_sensitivity.csv')

cat('=== Joinpoint segments (BIC selection) ===\n')
print(jp_seg_df, digits = 3, row.names = FALSE)
print(jp_aapc_df, digits = 3, row.names = FALSE)

# Joinpoint analysis of the 25+ age-standardized SEV (both sexes, 1990-2023)
sev_jp_rows <- list()
for (loc in core_locs) {
  ln <- core_names[as.character(loc)]
  ds <- subset(sev_full, location_id == loc & sex_id == 3); ds <- ds[order(ds$year), ]
  js <- fit_jp_exact(ds$year, ds$sev_asr25, sel_type = 'bic', kmax = 4)
  sev_jp_rows[[length(sev_jp_rows)+1]] <- cbind(location = ln, js$aapc,
                                                sev_1990 = ds$sev_asr25[ds$year==1990],
                                                sev_2023 = ds$sev_asr25[ds$year==2023])
}
sev_jp_df <- do.call(rbind, sev_jp_rows)
write_table(sev_jp_df, 'SEV_joinpoint_AAPC.csv')
cat('\n=== SEV 25+ ASR 1990 vs 2023 & AAPC ===\n')
print(sev_jp_df, digits = 4, row.names = FALSE)
