#!/usr/bin/env Rscript
# Recalculate 25+ age-standardized rates and three-factor count decomposition.
# Run from the repository root: Rscript R/01_age_standardization_decomposition.R

source(file.path('R', '00_paths.R'))

env <- new.env(parent = emptyenv())
load(rdata_file, envir = env)
ages <- c(10:20, 30:32, 235)
locations <- c(6, 67, 68)
causes <- c('Cardiovascular diseases', 'Ischemic heart disease',
            'Ischemic stroke', 'Lower extremity peripheral arterial disease')
measures <- c('Deaths', 'DALYs (Disability-Adjusted Life Years)')
weights <- data.frame(age_id = ages,
                      age_name = c(sprintf('%d-%d years', seq(25, 90, 5), seq(29, 94, 5)), '95+ years'),
                      source_weight = env$age_stand$std_population[7:21])
weights$weight_25plus <- weights$source_weight / sum(weights$source_weight)
stopifnot(length(ages) == 15, abs(sum(weights$weight_25plus) - 1) < 1e-12)
write.csv(weights, file.path(out_dir, 'standard_population_25plus.csv'), row.names = FALSE)

pop <- subset(env$population,
              location_id %in% locations & sex_name == 'Both' & year %in% 1990:2023 &
              age_id %in% ages & metric_name == 'Number',
              select = c(location_id, location_name, age_id, year, val))
names(pop)[names(pop) == 'val'] <- 'population'
rm(env); invisible(gc(verbose = FALSE))
if (nrow(pop) != 3 * 34 * 15 || anyNA(pop$population) || any(pop$population <= 0))
    stop('Population grid is incomplete or invalid.')

raw_all <- read.csv(raw_file, check.names = FALSE, stringsAsFactors = FALSE)
raw <- subset(raw_all, location_id %in% locations & sex_name == 'Both' &
              cause_name %in% causes & measure_name %in% measures &
              year %in% 1990:2023 & age_id %in% ages & metric_name %in% c('Rate', 'Number'))
key <- c('location_id', 'cause_name', 'measure_name', 'year', 'age_id')
if (anyDuplicated(raw[c(key, 'metric_name')])) stop('Duplicate GBD age-specific input rows.')
rate <- subset(raw, metric_name == 'Rate', select = c(key, 'val'))
number <- subset(raw, metric_name == 'Number', select = c(key, 'val'))
names(rate)[names(rate) == 'val'] <- 'rate_per_100k'
names(number)[names(number) == 'val'] <- 'gbd_number'
grid <- expand.grid(location_id = locations, cause_name = causes,
                    measure_name = measures, year = 1990:2023, age_id = ages,
                    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
d <- merge(grid, rate, by = key, all.x = TRUE, sort = FALSE)
d <- merge(d, number, by = key, all.x = TRUE, sort = FALSE)
missing <- is.na(d$rate_per_100k) | is.na(d$gbd_number)
allowed <- d$cause_name == 'Lower extremity peripheral arterial disease' & d$age_id %in% 10:12
if (any(missing & !allowed) || any(xor(is.na(d$rate_per_100k), is.na(d$gbd_number))))
    stop('Unexpected missing age-specific disease values.')
d$rate_per_100k[missing] <- 0
d$gbd_number[missing] <- 0
d <- merge(d, pop[c('location_id', 'age_id', 'year', 'population')],
           by = c('location_id', 'age_id', 'year'), all.x = TRUE, sort = FALSE)
d <- merge(d, aggregate(pop$population, by = list(year = pop$year), FUN = sum),
           by = 'year', all.x = TRUE, sort = FALSE)
names(d)[names(d) == 'x'] <- 'pooled_three_country_population'
d <- merge(d, aggregate(pop$population[pop$age_id %in% ages[4:15]],
                        by = list(year = pop$year[pop$age_id %in% ages[4:15]]), FUN = sum),
           by = 'year', all.x = TRUE, sort = FALSE)
names(d)[names(d) == 'x'] <- 'pooled_three_country_population_40plus'
d <- merge(d, weights[c('age_id', 'weight_25plus')], by = 'age_id', all.x = TRUE, sort = FALSE)
if (nrow(d) != 3 * 4 * 2 * 34 * 15 || anyNA(d)) stop('Final age grid is incomplete.')
d$number_from_rate <- d$rate_per_100k * d$population / 100000

row_gap <- max(abs(d$number_from_rate - d$gbd_number))
row_relative_gap <- max(abs(d$number_from_rate - d$gbd_number) / pmax(1, abs(d$gbd_number)))
if (row_relative_gap > 0.001) stop('Rdata population differs from the GBD export by more than 0.1%.')

group_key <- c('location_id', 'cause_name', 'measure_name', 'year')
groups <- split(d, do.call(interaction, c(d[group_key], list(drop = TRUE, lex.order = TRUE))))
yearly <- do.call(rbind, lapply(groups, function(x) {
    x <- x[match(ages, x$age_id), ]
    if (anyNA(x$age_id)) stop('A yearly age group is missing.')
    data.frame(location_id = x$location_id[1], location_name =
                   c('China', 'Japan', 'Republic of Korea')[match(x$location_id[1], locations)],
               cause_name = x$cause_name[1], measure_name = x$measure_name[1], year = x$year[1],
               age_standardized_rate_per_100k = sum(x$weight_25plus * x$rate_per_100k),
               crude_rate_using_Rdata_population_per_100k = sum(x$gbd_number) / sum(x$population) * 100000,
               number_25plus = sum(x$gbd_number), population_25plus = sum(x$population))
}))
yearly <- yearly[order(yearly$location_id, yearly$cause_name, yearly$measure_name, yearly$year), ]
rownames(yearly) <- NULL
# Same symmetric three-factor (six-order Shapley) decomposition as help.R.
# It decomposes *count change*. Standardization is separately applied above.
orders <- list(c('s','N','r'), c('s','r','N'), c('N','s','r'),
               c('N','r','s'), c('r','s','N'), c('r','N','s'))
burden <- function(s, N, r) N * sum(s * r) / 100000
decompose <- function(x, pooled = FALSE) {
    support <- if (pooled && x$cause_name[1] == causes[4]) ages[4:15] else ages
    x0 <- x[x$year == 1990, ][match(support, x$age_id[x$year == 1990]), ]
    x1 <- x[x$year == 2023, ][match(support, x$age_id[x$year == 2023]), ]
    if (anyNA(x0$age_id) || anyNA(x1$age_id)) stop('Decomposition age grid is incomplete.')
    pool_col <- if (pooled && x$cause_name[1] == causes[4])
                    'pooled_three_country_population_40plus' else 'pooled_three_country_population'
    N0 <- if (pooled) x0[[pool_col]][1] else sum(x0$population)
    N1 <- if (pooled) x1[[pool_col]][1] else sum(x1$population)
    p0 <- list(s = x0$population / N0, N = N0, r = x0$rate_per_100k)
    p1 <- list(s = x1$population / N1, N = N1, r = x1$rate_per_100k)
    effect <- c(s = 0, N = 0, r = 0)
    for (ord in orders) {
        p <- p0
        for (factor in ord) {
            before <- do.call(burden, p)
            p[[factor]] <- p1[[factor]]
            effect[factor] <- effect[factor] + (do.call(burden, p) - before) / 6
        }
    }
    b0 <- do.call(burden, p0); b1 <- do.call(burden, p1)
    delta <- b1 - b0
    if (abs(sum(effect) - delta) > 1e-7) stop('Decomposition does not sum to change.')
    data.frame(location_id = x$location_id[1],
               location_name = c('China', 'Japan', 'Republic of Korea')[match(x$location_id[1], locations)],
               cause_name = x$cause_name[1], measure_name = x$measure_name[1],
               number_1990 = b0, number_2023 = b1, overall_difference = delta,
               gbd_number_1990 = sum(x0$gbd_number), gbd_number_2023 = sum(x1$gbd_number),
               gbd_count_difference = sum(x1$gbd_number) - sum(x0$gbd_number),
               count_difference_gap = delta - (sum(x1$gbd_number) - sum(x0$gbd_number)),
               aging = effect['s'], population_growth = effect['N'],
               epidemiological_change = effect['r'],
               aging_percent = effect['s'] / delta * 100,
               population_growth_percent = effect['N'] / delta * 100,
               epidemiological_change_percent = effect['r'] / delta * 100)
}
decomp_groups <- split(d[d$year %in% c(1990, 2023), ],
                       do.call(interaction, c(d[d$year %in% c(1990, 2023), c('location_id','cause_name','measure_name')],
                                   list(drop = TRUE, lex.order = TRUE))))
decomp <- do.call(rbind, lapply(decomp_groups, decompose))
decomp <- decomp[order(decomp$location_id, decomp$cause_name, decomp$measure_name), ]
rownames(decomp) <- NULL
write.csv(decomp, file.path(out_dir, 'decomposition_1990_2023.csv'), row.names = FALSE)

# Diagnostic only: reproduce help.R's year-only population grouping.
legacy <- do.call(rbind, lapply(decomp_groups, decompose, pooled = TRUE))
legacy <- legacy[order(legacy$location_id, legacy$cause_name, legacy$measure_name), ]
rownames(legacy) <- NULL
compare <- merge(decomp[c('location_id','location_name','cause_name','measure_name',
                          'overall_difference','aging','population_growth','epidemiological_change')],
                 legacy[c('location_id','cause_name','measure_name','aging','population_growth',
                          'epidemiological_change')],
                 by = c('location_id','cause_name','measure_name'), suffixes = c('_corrected','_pooled_helpR'))
write.csv(compare, file.path(out_dir, 'comparison_with_previous_decomposition.csv'), row.names = FALSE)

# Compare to the 25+ aggregate rows supplied by GBD.
aggregate_raw <- subset(raw_all, location_id %in% locations & sex_name == 'Both' &
                        cause_name %in% causes & measure_name %in% measures &
                        age_id == 157 & metric_name == 'Number' & year %in% c(1990, 2023))
agg <- merge(yearly[yearly$year %in% c(1990, 2023), ],
             aggregate_raw[c(group_key, 'val')], by = group_key, all.x = TRUE)
agg_gap <- max(abs(agg$number_25plus - agg$val))
if (agg_gap > 1e-6) stop('Age-specific numbers do not sum to GBD 25+ aggregate.')
raw_crude <- subset(raw_all, location_id %in% locations & sex_name == 'Both' &
                    cause_name %in% causes & measure_name %in% measures &
                    age_id == 157 & metric_name == 'Rate' & year %in% 1990:2023,
                    select = c(group_key, 'val'))
names(raw_crude)[names(raw_crude) == 'val'] <- 'gbd_crude_25plus_rate_per_100k'
yearly <- merge(yearly, raw_crude, by = group_key, all.x = TRUE, sort = FALSE)
yearly <- yearly[order(yearly$location_id, yearly$cause_name, yearly$measure_name, yearly$year), ]
write.csv(yearly, file.path(out_dir, 'age_standardized_rates_1990_2023.csv'), row.names = FALSE)

# Check additivity across the three subtypes, which share one 25+ population grid.
check_cols <- c('overall_difference','aging','population_growth','epidemiological_change')
additive_gap <- 0
for (loc in locations) for (measure in measures) {
    rows <- decomp[decomp$location_id == loc & decomp$measure_name == measure, ]
    gap <- as.numeric(rows[rows$cause_name == causes[1], check_cols] -
                      colSums(rows[rows$cause_name != causes[1], check_cols]))
    additive_gap <- max(additive_gap, abs(gap))
}
if (additive_gap > 1e-6) stop('CVD decomposition is not additive across subtypes.')

checks <- data.frame(check = c('Age-rate-number max absolute gap',
                               'Age-rate-number max relative gap (Rdata population)',
                               'Age-sum versus GBD 25+ number max gap',
                               'Decomposition component-sum max gap',
                               'CVD versus subtype decomposition max gap',
                               'Rdata-decomposition versus GBD count difference max gap'),
                     value = c(row_gap, row_relative_gap, agg_gap,
                               max(abs(rowSums(decomp[c('aging','population_growth','epidemiological_change')])-
                                       decomp$overall_difference)), additive_gap,
                               max(abs(decomp$count_difference_gap))))
write.csv(checks, file.path(out_dir, 'validation_checks.csv'), row.names = FALSE)

summary <- yearly[yearly$year %in% c(1990, 2023), ]
write.csv(summary, file.path(out_dir, 'summary_1990_2023.csv'), row.names = FALSE)
cat('Wrote', nrow(yearly), 'annual ASR rows and', nrow(decomp), 'decomposition rows to', out_dir, '\n')
print(checks)
