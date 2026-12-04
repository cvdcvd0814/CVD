#!/usr/bin/env Rscript
# Run the full analysis in order.
#
#   Rscript run_all.R [--data-dir data] [--output-dir output] [--skip-bapc]
#
# --skip-bapc reuses existing BAPC outputs in <output-dir>/tables (the BAPC step is the slowest).

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default) {
  i <- match(flag, args)
  if (is.na(i)) default else args[i + 1]
}
if (!file.exists('run_all.R') || !dir.exists('R')) stop('Run this script from the repository root.')
options(lpa.repo_root = normalizePath('.'),
        lpa.data_dir = get_arg('--data-dir', 'data'),
        lpa.output_dir = get_arg('--output-dir', 'output'))

source('R/00_config.R')
missing <- input_files[!file.exists(file.path(data_dir, input_files))]
if (length(missing)) {
  stop('Missing input files in ', data_dir, ':\n  ', paste(missing, collapse = '\n  '),
       '\nSee data/README.md.')
}

steps <- c('01_rates_exposure.R', '02_decomposition.R', '03_joinpoint.R', '04_sex_age_crossover.R',
           '05_bapc_projection.R', '06_tables.R', '07_figures.R', '08_figure4_efigure8.R')
if ('--skip-bapc' %in% args) steps <- setdiff(steps, '05_bapc_projection.R')

for (s in steps) {
  cat(sprintf('\n==== %s ====\n', s))
  # each step runs in a fresh environment so that scripts do not depend on each other's objects
  sys.source(file.path('R', s), envir = new.env(parent = globalenv()))
}
cat(sprintf('\nAll steps finished. Tables: %s\nFigures: %s\n', tab_dir, fig_dir))
