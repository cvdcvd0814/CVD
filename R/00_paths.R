# Shared paths. Run all scripts from the repository root (see run_all.R).
# Input data are NOT distributed with this repository; see data/README.md.
raw_file   <- file.path('data', 'IHME-GBD_2023_DATA-648cc09d-1.csv')
rdata_file <- file.path('data', 'GBD.Rdata')
out_dir    <- 'output'
dir.create(out_dir, showWarnings = FALSE)
for (f in c(raw_file, rdata_file)) if (!file.exists(f)) stop('Missing input file: ', f, ' (see data/README.md)')
