#!/usr/bin/env Rscript
# 25+ age-standardized rates (approximate UI) and Joinpoint-type segmented regression.
source(file.path('R', '00_paths.R'))
raw <- read.csv(raw_file, stringsAsFactors = FALSE)
w <- read.csv(file.path(out_dir, 'standard_population_25plus.csv'))

# ---- ASR: sum_a w_a * rate_a; UI approximated by weighting age-specific lower/upper bounds
r <- subset(raw, metric_name == 'Rate' & age_id %in% w$age_id)
r$w <- w$weight_25plus[match(r$age_id, w$age_id)]
key <- c('location_name', 'sex_name', 'cause_name', 'measure_name', 'year')
asr <- aggregate(cbind(asr = val * w, asr_lower = lower * w, asr_upper = upper * w) ~
                 location_name + sex_name + cause_name + measure_name + year, data = r, FUN = sum)
crude <- subset(raw, metric_name == 'Rate' & age_name == '25+ years')[c(key, 'val', 'lower', 'upper')]
names(crude)[6:8] <- c('crude', 'crude_lower', 'crude_upper')
num <- subset(raw, metric_name == 'Number' & age_name == '25+ years')[c(key, 'val', 'lower', 'upper')]
names(num)[6:8] <- c('number', 'number_lower', 'number_upper')
out <- merge(merge(num, crude, by = key), asr, by = key)
out <- out[do.call(order, out[key]), ]
write.csv(out, file.path(out_dir, 'ASR_25plus_all.csv'), row.names = FALSE)

# ---- Joinpoint (same workflow that reproduces the original crude-rate results)
source(file.path('R', '02_joinpoint_function.R'))
jp_one <- function(d) { d <- d[order(d$year), ]; j <- joinpoint(d$year, d$asr)
  list(seg = j$segments, aapc = j$aapc, fit = data.frame(year = d$year, fitted = j$fitted)) }
segs <- list(); aapcs <- list(); fits <- list()
for (loc in c('China', 'Japan', 'Republic of Korea')) for (m in unique(out$measure_name)) {
  d <- subset(out, location_name == loc & sex_name == 'Both' & cause_name == 'Cardiovascular diseases' & measure_name == m)
  j <- jp_one(d)
  segs[[length(segs) + 1]] <- cbind(location = loc, measure = m, j$seg)
  aapcs[[length(aapcs) + 1]] <- data.frame(location = loc, measure = m, t(j$aapc))
  fits[[length(fits) + 1]] <- cbind(location = loc, measure = m, j$fit, observed = d$asr[order(d$year)])
}
seg <- do.call(rbind, segs); aa <- do.call(rbind, aapcs)
write.csv(seg, file.path(out_dir, 'joinpoint_APC_ASR.csv'), row.names = FALSE)
write.csv(aa, file.path(out_dir, 'joinpoint_AAPC_ASR.csv'), row.names = FALSE)
write.csv(do.call(rbind, fits), file.path(out_dir, 'joinpoint_fitted_ASR.csv'), row.names = FALSE)
print(seg, digits = 3); print(aa, digits = 3)
