#!/usr/bin/env Rscript
# eFigure 5: observed vs BAPC-predicted all-age (25+) counts, holdout 2019-2023.
out_dir <- 'output'
library(ggplot2)
a <- read.csv(file.path(out_dir, 'bapc_validation_agespecific.csv'))
s <- do.call(rbind, lapply(split(a, list(a$location, a$cause, a$measure, a$year), drop = TRUE),
  function(z) data.frame(z[1, c('location', 'cause', 'measure', 'year')],
                         observed = sum(z$observed), pred = sum(z$pred_mean),
                         sd = sqrt(sum(z$pred_sd^2)))))
s$lo <- pmax(s$pred - 1.96 * s$sd, 0); s$hi <- s$pred + 1.96 * s$sd
bad <- s$cause == 'LEAD' & s$measure == 'Deaths'
s[bad, c('pred', 'lo', 'hi')] <- NA
s$panel <- factor(paste(s$cause, s$measure),
                  levels = paste(rep(c('CVDs', 'IHD', 'Stroke', 'LEAD'), each = 2), c('Deaths', 'DALYs')))
levels(s$panel) <- sub('Stroke', 'Ischemic stroke', levels(s$panel))
s$location <- factor(s$location, c('China', 'Japan', 'Republic of Korea'))
s$phase <- ifelse(s$year >= 2019, 'Predicted (2019-2023, held out)', 'Fitted (1990-2018)')
p <- ggplot(s, aes(year)) +
  annotate('rect', xmin = 2018.5, xmax = 2023.5, ymin = -Inf, ymax = Inf, fill = 'grey92') +
  geom_line(aes(y = pred, colour = phase), linewidth = 0.6, na.rm = TRUE) +
  geom_point(aes(y = observed), size = 0.7, colour = 'black') +
  geom_text(data = subset(s, bad & year == 2006), aes(x = year, y = Inf, label = 'Not estimable\n(sparse counts)'),
            vjust = 1.4, size = 2.6, colour = 'grey30') +
  facet_wrap(~ panel + location, ncol = 3, scales = 'free_y', labeller = function(l) list(paste0(l$location, ': ', l$panel))) +
  scale_colour_manual(values = c('Fitted (1990-2018)' = '#3c5488',
                                 'Predicted (2019-2023, held out)' = '#e64b35'), name = NULL) +
  scale_x_continuous(breaks = seq(1990, 2020, 10)) +
  scale_y_continuous(labels = function(x) format(x, big.mark = ',', scientific = FALSE, trim = TRUE)) +
  labs(x = 'Year', y = NULL) +
  theme_bw(base_size = 9) +
  theme(legend.position = 'top', strip.background = element_blank(), strip.text = element_text(face = 'bold'),
        panel.grid.minor = element_blank())
ggsave(file.path(out_dir, 'eFigure5.pdf'), p, width = 8.5, height = 12)
ggsave(file.path(out_dir, 'eFigure5.png'), p, width = 8.5, height = 12, dpi = 300)
ggsave(file.path(out_dir, 'eFigure 5.tif'), p, width = 8.5, height = 12, dpi = 300, compression = 'lzw')
