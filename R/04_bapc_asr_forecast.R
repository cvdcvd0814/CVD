#!/usr/bin/env Rscript
# BAPC forecasts of 25+ age-standardized CVD death and DALY rates to 2035
# (same specification as eTable 4; country-specific populations; GBD 25+ standard weights).
source(file.path('R', '00_paths.R'))
suppressPackageStartupMessages({library(BAPC); library(INLA)})
env <- new.env(); load(rdata_file, envir = env)
ages <- c(10:20, 30:32, 235); locs <- c(China = 6, Japan = 67, 'Republic of Korea' = 68)
w <- env$age_stand$std_population[7:21]; w <- w / sum(w)
gpop <- subset(env$GBDpop1990_2100, location_id %in% locs & sex_name == 'Both' & age_id %in% ages & year %in% 1990:2035)
rm(env); invisible(gc(verbose = FALSE))
raw <- read.csv(raw_file)
raw <- subset(raw, location_id %in% locs & sex_name == 'Both' & age_id %in% ages & cause_name == 'Cardiovascular diseases')
# Population implied by the GBD 2023 extract (Number / Rate), so fitted ASRs match the reported GBD rates;
# 2024-2035 extrapolated with the age-specific growth of GBDpop1990_2100 relative to 2023.
nr <- merge(subset(raw, metric_name == 'Number'), subset(raw, metric_name == 'Rate'),
            by = c('location_id', 'measure_name', 'age_id', 'year'), suffixes = c('', '_rate'))
nr$pop <- nr$val / nr$val_rate * 1e5
impl <- aggregate(pop ~ location_id + age_id + year, data = subset(nr, measure_name == 'DALYs (Disability-Adjusted Life Years)'), FUN = mean)
raw <- subset(raw, metric_name == 'Number')
res <- list()
for (ln in names(locs)) for (m in c('Deaths', 'DALYs (Disability-Adjusted Life Years)')) {
  d <- subset(raw, location_id == locs[[ln]] & measure_name == m)
  obs <- sapply(ages, function(g) round(d$val[d$age_id == g][order(d$year[d$age_id == g])]))
  cases <- rbind(obs, matrix(NA, 12, length(ages))); dimnames(cases) <- list(1990:2035, ages)
  pop <- sapply(ages, function(g) {
    z <- gpop[gpop$location_id == locs[[ln]] & gpop$age_id == g, ]; z <- z$val[order(z$year)]
    h <- impl[impl$location_id == locs[[ln]] & impl$age_id == g, ]; h <- h$pop[order(h$year)]
    c(h, h[34] * z[35:46] / z[34]) })
  dimnames(pop) <- dimnames(cases)
  apc <- APCList(as.data.frame(cases), as.data.frame(pop), gf = 5)
  fit <- BAPC(apc, predict = list(npredict = 12, retro = TRUE), verbose = FALSE, secondDiff = FALSE,
              model = list(age = list(model = 'rw2', prior = 'loggamma', param = c(1, 0.00005)),
                           period = list(include = TRUE, model = 'rw1', prior = 'loggamma', param = c(1, 0.00005)),
                           cohort = list(include = TRUE, model = 'rw2', prior = 'loggamma', param = c(1, 0.00005)),
                           overdis = list(include = TRUE, model = 'iid', prior = 'loggamma', param = c(1, 0.005))),
              stdweight = w)
  a <- agestd.rate(fit)
  res[[length(res) + 1]] <- data.frame(location = ln, measure = ifelse(m == 'Deaths', 'Deaths', 'DALYs'),
                                       year = 1990:2035, asr = a[, 1] * 1e5, sd = a[, 2] * 1e5)
  message(ln, ' ', m, ' done')
}
out <- do.call(rbind, res)
out$lower <- pmax(out$asr - 1.96 * out$sd, 0); out$upper <- out$asr + 1.96 * out$sd
write.csv(out, file.path(out_dir, 'BAPC_ASR_forecast_2035.csv'), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, 'sessionInfo_bapc_asr.txt'))
