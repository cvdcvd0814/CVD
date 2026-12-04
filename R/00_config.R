# Shared configuration: input/output locations, GBD identifiers, and helper functions.
#
# Paths default to <repo>/data (inputs) and <repo>/output (results). They can be changed with
#   Rscript run_all.R --data-dir <dir> --output-dir <dir>
# or, when a script is run on its own, with the environment variables LPA_DATA_DIR and LPA_OUTPUT_DIR.

find_repo_root <- function() {
  root <- getOption('lpa.repo_root')
  if (!is.null(root)) return(root)
  if (file.exists('run_all.R') && dir.exists('R')) return(normalizePath('.'))
  if (file.exists(file.path('..', 'run_all.R'))) return(normalizePath('..'))
  stop('Run the scripts from the repository root (the folder that contains run_all.R).')
}

repo_root <- find_repo_root()
data_dir <- getOption('lpa.data_dir', Sys.getenv('LPA_DATA_DIR', file.path(repo_root, 'data')))
output_dir <- getOption('lpa.output_dir', Sys.getenv('LPA_OUTPUT_DIR', file.path(repo_root, 'output')))
data_dir <- normalizePath(data_dir, mustWork = FALSE)
output_dir <- normalizePath(output_dir, mustWork = FALSE)

is_within <- function(a, b) startsWith(paste0(a, '/'), paste0(b, '/'))
if (is_within(data_dir, output_dir) || is_within(output_dir, data_dir)) {
  stop('The input and output directories must be different and must not contain each other.')
}

tab_dir <- file.path(output_dir, 'tables')
fig_dir <- file.path(output_dir, 'figures')
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

input_files <- c(
  lpa = 'GBD2023_LPA_Attributable_1990_2023.csv.gz',
  total = 'GBD2023_Total_Cause_Burden_1990_2023.csv.gz',
  sev = 'GBD2023_LPA_SEV_1990_2023.csv.gz',
  pop = 'GBD2023_Population_1990_2023.csv.gz',
  pop_proj = 'IHME_Population_Projection_2023_2035.csv'
)

read_input <- function(key) {
  f <- file.path(data_dir, input_files[[key]])
  if (!file.exists(f)) {
    stop(sprintf('Missing input file: %s\nSee data/README.md for how to obtain and prepare it.', f))
  }
  read.csv(if (grepl('\\.gz$', f)) gzfile(f) else f, stringsAsFactors = FALSE)
}

read_table <- function(name) {
  f <- file.path(tab_dir, name)
  if (!file.exists(f)) stop(sprintf('Missing intermediate table %s; run the earlier analysis scripts first.', f))
  read.csv(f, stringsAsFactors = FALSE)
}

write_table <- function(df, name) write.csv(df, file.path(tab_dir, name), row.names = FALSE)

# GBD identifiers
ages15 <- c(10:20, 30:32, 235)                 # 25-29, ..., 90-94, 95+ years
ages12_40plus <- c(13:20, 30:32, 235)          # 40-44, ..., 95+ years
ages_under25 <- c(1, 6, 7, 8, 9)               # <5, 5-9, ..., 20-24 years
age_names15 <- c(sprintf('%d-%d years', seq(25, 90, 5), seq(29, 94, 5)), '95+ years')
core_locs <- c(6, 67, 68)
core_names <- c('6' = 'China', '67' = 'Japan', '68' = 'Republic of Korea')
# cause_id: 491 = cardiovascular diseases (here the low-physical-activity-attributable total equals the
# sum of the three linked outcomes, reported as ASCVD); 493 = ischemic heart disease; 495 = ischemic
# stroke; 502 = lower extremity peripheral arterial disease. measure_id: 1 = deaths, 2 = DALYs.
# metric_id: 1 = number, 2 = percent, 3 = rate per 100,000.
SEED <- 20261125

# Split-normal sampler given a point estimate and 95% UI (handles asymmetric and negative bounds).
r_splitnorm <- function(n, val, lo, hi, z = NULL) {
  if (is.null(z)) z <- rnorm(n)
  sd_lo <- pmax((val - lo) / 1.959964, 0)
  sd_hi <- pmax((hi - val) / 1.959964, 0)
  ifelse(z < 0, val + z * sd_lo, val + z * sd_hi)
}
