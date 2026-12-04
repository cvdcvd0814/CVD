#!/usr/bin/env Rscript
# Convert GBD Results Tool exports into the input files read by the analysis (see data/README.md).
#
# Usage (from the repository root):
#   Rscript R/prepare_inputs.R --raw-dir <folder with GBD exports> [--projection <file>] [--data-dir data]
#
# All CSV files in --raw-dir (searched recursively; .csv, .csv.gz, or .zip containing CSV files) are combined.
# Exports must include the ID columns (measure_id, location_id, sex_id, age_id, metric_id, and cause_id/rei_id
# where applicable). Rows are assigned to input files as follows:
#   rei_id 125 (low physical activity), measure Deaths/DALYs          -> GBD2023_LPA_Attributable_1990_2023.csv.gz
#   rei_id 125, measure 29 (summary exposure value)                   -> GBD2023_LPA_SEV_1990_2023.csv.gz
#   measure 44 (population)                                           -> GBD2023_Population_1990_2023.csv.gz
#   cause-level estimates without a risk factor                       -> GBD2023_Total_Cause_Burden_1990_2023.csv.gz
# --projection: IHME population projection table with columns location_id, age_id, year, val and either
# sex_id or sex_name; both-sex rows for 2023-2035 are written to IHME_Population_Projection_2023_2035.csv.

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i)) default else args[i + 1]
}
raw_dir <- get_arg('--raw-dir')
proj_file <- get_arg('--projection')
out_dir <- get_arg('--data-dir', 'data')
if (is.null(raw_dir) && is.null(proj_file)) stop('Give --raw-dir and/or --projection. See data/README.md.')
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

read_any <- function(f) {
  if (grepl('\\.zip$', f, ignore.case = TRUE)) {
    inner <- grep('\\.csv$', unzip(f, list = TRUE)$Name, value = TRUE)
    return(do.call(rbind, lapply(inner, function(x) read.csv(unz(f, x), stringsAsFactors = FALSE))))
  }
  read.csv(if (grepl('\\.gz$', f)) gzfile(f) else f, stringsAsFactors = FALSE)
}

write_gz <- function(df, name) {
  con <- gzfile(file.path(out_dir, name), 'w')
  write.csv(df, con, row.names = FALSE)
  close(con)
  cat(sprintf('Wrote %s (%d rows)\n', name, nrow(df)))
}

if (!is.null(raw_dir)) {
  files <- list.files(raw_dir, pattern = '\\.(csv|csv\\.gz|zip)$', recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  if (length(files) == 0) stop('No CSV or ZIP files found in ', raw_dir)
  parts <- lapply(files, read_any)
  all_cols <- unique(unlist(lapply(parts, names)))
  parts <- lapply(parts, function(d) { for (c in setdiff(all_cols, names(d))) d[[c]] <- NA; d[, all_cols] })
  raw <- do.call(rbind, parts)
  need <- c('measure_id', 'location_id', 'sex_id', 'age_id', 'metric_id', 'year', 'val', 'upper', 'lower')
  miss <- setdiff(need, names(raw))
  if (length(miss)) stop('Exports lack required columns: ', paste(miss, collapse = ', '), '. Include ID columns when exporting.')
  if (!'rei_id' %in% names(raw)) raw$rei_id <- NA
  if (!'cause_id' %in% names(raw)) raw$cause_id <- NA
  raw <- unique(raw)

  key <- c('measure_id', 'location_id', 'sex_id', 'age_id', 'cause_id', 'rei_id', 'metric_id', 'year')
  dup <- duplicated(raw[, key])
  if (any(dup)) stop(sum(dup), ' rows share the same key with different values; check for overlapping exports.')

  has_risk <- !is.na(raw$rei_id) & raw$rei_id == 125
  sets <- list(
    'GBD2023_LPA_Attributable_1990_2023.csv.gz' = has_risk & raw$measure_id %in% c(1, 2),
    'GBD2023_LPA_SEV_1990_2023.csv.gz' = has_risk & raw$measure_id == 29,
    'GBD2023_Population_1990_2023.csv.gz' = raw$measure_id == 44,
    'GBD2023_Total_Cause_Burden_1990_2023.csv.gz' = is.na(raw$rei_id) & !is.na(raw$cause_id) & raw$measure_id != 44
  )
  for (nm in names(sets)) {
    d <- raw[sets[[nm]], , drop = FALSE]
    d <- d[, colSums(!is.na(d)) > 0, drop = FALSE]
    if (nrow(d) == 0) warning('No rows for ', nm) else write_gz(d, nm)
  }
}

if (!is.null(proj_file)) {
  p <- read_any(proj_file)
  if ('sex_id' %in% names(p)) p <- p[p$sex_id == 3, ] else if ('sex_name' %in% names(p)) p <- p[p$sex_name == 'Both', ]
  p <- p[p$year %in% 2023:2035 & p$location_id %in% c(6, 67, 68) & p$age_id %in% c(10:20, 30:32, 235),
         c('location_id', 'age_id', 'year', 'val')]
  if (anyDuplicated(p[, c('location_id', 'age_id', 'year')])) stop('Duplicated location/age/year rows in the projection file.')
  write.csv(p, file.path(out_dir, 'IHME_Population_Projection_2023_2035.csv'), row.names = FALSE)
  cat(sprintf('Wrote IHME_Population_Projection_2023_2035.csv (%d rows)\n', nrow(p)))
}
