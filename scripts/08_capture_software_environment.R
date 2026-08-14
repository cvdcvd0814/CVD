#!/usr/bin/env Rscript

root <- normalizePath(".", winslash = "/", mustWork = TRUE)
out <- file.path(root, "software")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

packages <- c(
  "BAPC", "INLA", "data.table", "dplyr", "tidyr", "ggplot2",
  "patchwork", "scales", "segmented", "ggsci", "ggrepel", "purrr",
  "readr", "tibble", "renv"
)
versions <- data.frame(
  package = packages,
  version = vapply(packages, function(x) {
    if (requireNamespace(x, quietly = TRUE)) as.character(packageVersion(x))
    else NA_character_
  }, character(1)),
  stringsAsFactors = FALSE
)
data.table::fwrite(versions, file.path(out, "package_versions.csv"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
