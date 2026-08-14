#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

root <- normalizePath(".", winslash = "/", mustWork = TRUE)
files <- list.files(root, recursive = TRUE, all.files = TRUE,
                    full.names = TRUE, include.dirs = FALSE)
relative <- substring(files, nchar(root) + 2L)
keep <- !grepl("(^|/)renv/library/|(^|/)renv/staging/|(^|/)\\.git/|(^|/)\\.DS_Store$|^CVD/|^checksums\\.sha256$|^FILE_MANIFEST\\.csv$",
              relative)
files <- files[keep]
relative <- relative[keep]
info <- file.info(files)

manifest <- data.table(
  path = relative,
  size_bytes = info$size,
  category = fifelse(grepl("^data/raw/", relative), "raw data",
              fifelse(grepl("^data/auxiliary/", relative), "auxiliary input",
              fifelse(grepl("^data/derived/|^tables/", relative), "derived result",
              fifelse(grepl("^scripts/", relative), "analysis code",
              fifelse(grepl("^figures/published/", relative), "published figure",
              fifelse(grepl("^figures/", relative), "regenerated figure",
              fifelse(grepl("^software/|^renv", relative), "software environment",
                       "documentation")))))))
)
setorder(manifest, path)
fwrite(manifest, file.path(root, "FILE_MANIFEST.csv"))
