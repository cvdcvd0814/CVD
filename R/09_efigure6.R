#!/usr/bin/env Rscript
# eFigure 6: BAPC projections of 25+ age-standardized CVD death and DALY rates to 2035.
out_dir <- 'output'
library(ggplot2)
b <- read.csv(file.path(out_dir, 'BAPC_ASR_forecast_2035.csv'))
o <- read.csv(file.path(out_dir, 'ASR_25plus_all.csv'))
o <- subset(o, sex_name == 'Both' & cause_name == 'Cardiovascular diseases')
o$measure <- ifelse(o$measure_name == 'Deaths', 'Deaths', 'DALYs'); names(o)[names(o) == 'location_name'] <- 'location'
b$measure <- factor(b$measure, c('Deaths', 'DALYs'), c('Age-standardized death rate', 'Age-standardized DALY rate'))
o$measure <- factor(o$measure, c('Deaths', 'DALYs'), c('Age-standardized death rate', 'Age-standardized DALY rate'))
p <- ggplot(b, aes(year)) +
  geom_ribbon(data = subset(b, year >= 2023), aes(ymin = lower, ymax = upper), fill = '#e64b35', alpha = 0.2) +
  geom_line(data = subset(b, year <= 2023), aes(y = asr), colour = '#3c5488') +
  geom_line(data = subset(b, year >= 2023), aes(y = asr), colour = '#e64b35') +
  geom_point(data = o, aes(year, asr), size = 0.8) +
  geom_vline(xintercept = 2023, linetype = 'dashed', colour = 'grey50') +
  facet_wrap(~ measure + location, scales = 'free_y', ncol = 3,
             labeller = function(l) list(paste0(l$location, ': ', sub('Age-standardized ', '', l$measure)))) +
  scale_x_continuous(breaks = seq(1990, 2035, 10)) + expand_limits(y = 0) +
  labs(x = 'Year', y = 'Age-standardized rate per 100 000 (adults aged 25+)') +
  theme_bw(base_size = 11) + theme(strip.background = element_blank(), strip.text = element_text(face = 'bold'),
                                   panel.grid.minor = element_blank())
for (ext in c('png', 'pdf')) ggsave(file.path(out_dir, paste0('eFigure6.', ext)), p, width = 10, height = 6.5, dpi = 300)
ggsave(file.path(out_dir, 'eFigure 6.tif'), p, width = 10, height = 6.5, dpi = 300, compression = 'lzw')
