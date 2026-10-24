#!/usr/bin/env Rscript
# Reproduce all analyses from the repository root: Rscript run_all.R
# Inputs must first be placed in data/ (see data/README.md). Outputs are written to output/.
scripts <- c('01_age_standardization_decomposition.R', '03_asr_joinpoint.R', '04_bapc_asr_forecast.R',
             '05_bapc_temporal_validation.R', '06_figure1_figure2.R', '07_figure4.R',
             '08_efigure5.R', '09_efigure6.R')
for (s in scripts) {
  message('Running ', s)
  status <- system2('Rscript', file.path('R', s))
  if (status != 0) stop('Script failed: ', s)
}
