#!/usr/bin/env Rscript
# Figure 4 (corrected, country-specific populations) in the style of the original figure.
out_dir <- 'output'
library(ggplot2)
d <- read.csv(file.path(out_dir, 'decomposition_1990_2023.csv'), check.names = FALSE)
d$location_name <- factor(d$location_name, c('China', 'Japan', 'Republic of Korea'))
cols <- c(Aging = '#e64b35', 'Epidemiological change' = '#4dbbd5', 'Population growth' = '#00a087')
lab <- function(x) format(x, big.mark = ',', scientific = FALSE, trim = TRUE)
titles <- c('A  CVDs, deaths', 'B  CVDs, DALYs', 'C  Ischemic heart disease, deaths',
            'D  Ischemic heart disease, DALYs', 'E  Ischemic stroke, deaths', 'F  Ischemic stroke, DALYs',
            'G  LEAD, deaths', 'H  LEAD, DALYs')
causes <- c('Cardiovascular diseases', 'Ischemic heart disease', 'Ischemic stroke',
            'Lower extremity peripheral arterial disease')
d$panel <- factor(titles[(match(d$cause_name, causes) - 1) * 2 + ifelse(d$measure_name == 'Deaths', 1, 2)], titles)
long <- rbind(data.frame(d[c('panel', 'location_name')], effect = 'Aging', value = d$aging),
              data.frame(d[c('panel', 'location_name')], effect = 'Population growth', value = d$population_growth),
              data.frame(d[c('panel', 'location_name')], effect = 'Epidemiological change', value = d$epidemiological_change))
p <- ggplot(long, aes(value, location_name, fill = effect)) +
  geom_col(width = 0.8) +
  geom_vline(xintercept = 0, colour = 'grey40', linewidth = 0.3) +
  geom_point(data = d, aes(overall_difference, location_name), inherit.aes = FALSE, size = 2.2) +
  facet_wrap(~ panel, ncol = 2, scales = 'free_x') +
  scale_fill_manual(values = cols, name = NULL) +
  scale_x_continuous(labels = lab, expand = expansion(mult = 0.06)) +
  labs(x = 'Change in number of deaths or DALYs, 1990-2023', y = NULL) +
  theme_bw(base_size = 12) +
  theme(legend.position = 'top', strip.background = element_blank(),
        strip.text = element_text(face = 'bold', hjust = 0, size = 12),
        axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.minor = element_blank(), panel.spacing.x = unit(2, 'lines'))
for (ext in c('pdf', 'png')) ggsave(file.path(out_dir, paste0('Figure 4_corrected.', ext)), p,
                                    width = 13, height = 12, dpi = 300)
ggsave(file.path(out_dir, 'Figure 4_corrected.tif'), p, width = 13, height = 12, dpi = 300, compression = 'lzw')
