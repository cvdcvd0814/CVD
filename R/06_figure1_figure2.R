#!/usr/bin/env Rscript
# Figure 1 (2023 counts and 25+ ASR) and Figure 2 (Joinpoint on 25+ ASR), original styling.
out_dir <- 'output'
suppressPackageStartupMessages({library(ggplot2); library(grid); library(gridExtra)})
a <- read.csv(file.path(out_dir, 'ASR_25plus_all.csv'))
a$measure <- ifelse(a$measure_name == 'Deaths', 'Deaths', 'DALYs')
save_fig <- function(g, stem, w, h) {
  for (ext in c('png', 'pdf')) ggsave(file.path(out_dir, paste0(stem, '.', ext)), g, width = w, height = h, dpi = 300)
  ggsave(file.path(out_dir, paste0(stem, '.tif')), g, width = w, height = h, dpi = 300, compression = 'lzw')
}
tag <- function(p, l) p + labs(tag = l) + theme(plot.tag = element_text(size = 28),
                                               plot.margin = margin(25, 10, 5, 10))

# ---- Figure 1
d23 <- subset(a, year == 2023 & sex_name == 'Both' & cause_name == 'Cardiovascular diseases')
bar <- function(m, v, ylab) ggplot(subset(d23, measure == m), aes(location_name, .data[[v]])) +
  geom_col(fill = '#e64b35', width = 0.7) + labs(x = NULL, y = ylab) + theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
f1 <- arrangeGrob(tag(bar('Deaths', 'number', 'Death number'), 'A'),
                  tag(bar('Deaths', 'asr', 'Death rate (ASR)'), 'B'),
                  tag(bar('DALYs', 'number', 'DALYs number'), 'C'),
                  tag(bar('DALYs', 'asr', 'DALYs rate (ASR)'), 'D'), ncol = 2)
save_fig(f1, 'Figure 1_ASR', 10, 6.5)

# ---- Figure 2
f <- read.csv(file.path(out_dir, 'joinpoint_fitted_ASR.csv'))
s <- read.csv(file.path(out_dir, 'joinpoint_APC_ASR.csv'))
f$measure <- ifelse(f$measure == 'Deaths', 'Deaths', 'DALYs'); s$measure <- ifelse(s$measure == 'Deaths', 'Deaths', 'DALYs')
jp_plot <- function(loc, m) {
  z <- subset(f, location == loc & measure == m); br <- unique(c(subset(s, location == loc & measure == m)$start, 2023))
  lab <- data.frame(year = br, y = z$fitted[match(br, z$year)])
  ggplot(z, aes(year)) + geom_vline(xintercept = br, linetype = 'dashed') +
    geom_point(aes(y = observed), colour = '#7B68EE', size = 1) + geom_line(aes(y = fitted), colour = 'red') +
    geom_text(data = lab, aes(year, y, label = year), vjust = -1, hjust = -0.1, size = 3.5) +
    scale_x_continuous(breaks = seq(1990, 2020, 5), limits = c(1989, 2026)) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) + coord_cartesian(clip = 'off') +
    labs(x = 'Time', y = ifelse(m == 'Deaths', 'Age-standardized death rate', 'Age-standardized DALY rate')) +
    theme_bw(base_size = 13)
}
ps <- list(); L <- LETTERS
for (loc in c('China', 'Japan', 'Republic of Korea')) for (m in c('Deaths', 'DALYs'))
  ps[[length(ps) + 1]] <- tag(jp_plot(loc, m), L[length(ps) + 1])
save_fig(arrangeGrob(grobs = ps, ncol = 2), 'Figure 2_ASR', 10, 11.5)
