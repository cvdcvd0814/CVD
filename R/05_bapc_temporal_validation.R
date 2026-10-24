#!/usr/bin/env Rscript
# Five-year temporal validation of BAPC: fit 1990-2018, predict 2019-2023.
# Same settings as help.R (eTable 4); run for China, Japan, Republic of Korea.
source(file.path('R', '00_paths.R'))
suppressPackageStartupMessages({library(BAPC); library(INLA)})

env <- new.env(); load(rdata_file, envir = env)
ages <- c(10:20, 30:32, 235)
w <- env$age_stand$std_population[7:21]; names(w) <- ages
locs <- c(China = 6, Japan = 67, 'Republic of Korea' = 68)
gpop <- subset(env$GBDpop1990_2100, location_id %in% locs & sex_name == 'Both' &
               age_id %in% ages & year %in% 1990:2023)
rm(env); invisible(gc(verbose = FALSE))

raw <- read.csv(raw_file, check.names = FALSE, stringsAsFactors = FALSE)
raw <- subset(raw, location_id %in% locs & sex_name == 'Both' & metric_name == 'Number' &
              age_id %in% ages & year %in% 1990:2023)
causes <- c(CVDs = 'Cardiovascular diseases', IHD = 'Ischemic heart disease',
            Stroke = 'Ischemic stroke', LEAD = 'Lower extremity peripheral arterial disease')
measures <- c(Deaths = 'Deaths', DALYs = 'DALYs (Disability-Adjusted Life Years)')
hold <- 2019:2023; fit_years <- 1990:2018

run_one <- function(loc, cause, measure) {
  d <- subset(raw, location_id == loc & cause_name == cause & measure_name == measure)
  a <- ages[ages %in% d$age_id]                      # missing age groups excluded
  obs <- sapply(a, function(g) round(d$val[d$age_id == g][order(d$year[d$age_id == g])]))
  dimnames(obs) <- list(1990:2023, a)
  pop <- sapply(a, function(g) { z <- gpop[gpop$location_id == loc & gpop$age_id == g, ]
                                 z$val[order(z$year)] })
  dimnames(pop) <- dimnames(obs)
  cases <- as.data.frame(obs); cases[as.character(hold), ] <- NA
  apc <- APCList(cases, as.data.frame(pop), gf = 5)
  sw <- w[as.character(a)] / sum(w[as.character(a)])
  fit <- tryCatch(
    BAPC(apc, predict = list(npredict = 0, retro = TRUE), verbose = FALSE, secondDiff = FALSE,
         model = list(age = list(model = 'rw2', prior = 'loggamma', param = c(1, 0.00005)),
                      period = list(include = TRUE, model = 'rw1', prior = 'loggamma', param = c(1, 0.00005)),
                      cohort = list(include = TRUE, model = 'rw2', prior = 'loggamma', param = c(1, 0.00005)),
                      overdis = list(include = TRUE, model = 'iid', prior = 'loggamma', param = c(1, 0.005))),
         stdweight = sw),
    error = function(e) { message('fallback: ', e$message)
      BAPC(apc, predict = list(npredict = 0, retro = TRUE), verbose = FALSE,
           secondDiff = FALSE, stdweight = sw) })
  pr <- agespec.proj(fit)
  do.call(rbind, lapply(seq_along(a), function(i) data.frame(
    location = names(locs)[locs == loc], age_id = a[i], year = 1990:2023,
    observed = obs[, i], pred_mean = pr[[i]][, 1], pred_sd = pr[[i]][, 2])))
}

res <- list()
for (ln in names(locs)) for (cn in names(causes)) for (mn in names(measures)) {
  message(ln, ' ', cn, ' ', mn)
  r <- run_one(locs[[ln]], causes[[cn]], measures[[mn]])
  r$cause <- cn; r$measure <- mn
  res[[length(res) + 1]] <- r
}
all <- do.call(rbind, res)
write.csv(all, file.path(out_dir, 'bapc_validation_agespecific.csv'), row.names = FALSE)

metrics <- function(z) {
  e <- z$pred_mean - z$observed
  lo80 <- pmax(z$pred_mean - 1.2816 * z$pred_sd, 0); hi80 <- z$pred_mean + 1.2816 * z$pred_sd
  lo95 <- pmax(z$pred_mean - 1.96 * z$pred_sd, 0);   hi95 <- z$pred_mean + 1.96 * z$pred_sd
  pos <- z$observed > 0
  data.frame(n_cells = nrow(z), MAE = mean(abs(e)), RMSE = sqrt(mean(e^2)),
             MAPE = 100 * mean(abs(e[pos]) / z$observed[pos]),
             WAPE = 100 * sum(abs(e)) / sum(z$observed),
             Bias = 100 * (sum(z$pred_mean) - sum(z$observed)) / sum(z$observed),
             Cov80 = 100 * mean(z$observed >= lo80 & z$observed <= hi80),
             Cov95 = 100 * mean(z$observed >= lo95 & z$observed <= hi95))
}
h <- all[all$year %in% hold, ]
tab <- do.call(rbind, lapply(split(h, list(h$location, h$cause, h$measure), drop = TRUE),
  function(z) cbind(z[1, c('location', 'cause', 'measure')], metrics(z))))
tab$location <- factor(tab$location, names(locs)); tab$cause <- factor(tab$cause, names(causes))
tab$measure <- factor(tab$measure, names(measures))
tab <- tab[order(tab$location, tab$cause, tab$measure), ]
write.csv(tab, file.path(out_dir, 'eTable3_validation_metrics.csv'), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, 'sessionInfo.txt'))
print(tab, digits = 4)
