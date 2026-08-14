# Data and code provenance

This document defines how each class of repository material should be
described in the manuscript, submission system, GitHub repository, and data
archive. It prevents secondary source data, author-generated derivative data,
and different forms of analysis code from being conflated.

## Data classification

| Location | Contents | Provenance | Correct metadata description |
|---|---|---|---|
| `data/raw/` | Exact GBD Results Tool CSV used in the study | Unmodified secondary source data from IHME | “Exact unmodified study-specific IHME GBD 2023 export (secondary data)” |
| `data/gbd_query_settings.csv` | Recorded query dimensions and identifiers | Author-created documentation of the source-data query | “Query metadata” |
| `data/auxiliary/` | Population exposures, population projections, standard weights, and age lookup | Exact study-specific extracts from objects used in the original analysis workspace | “Study-specific auxiliary analysis inputs” |
| `data/derived/` | Decomposition, BAPC forecast, and validation results | Author-generated outputs derived from source data and auxiliary inputs | “Analysis-ready derivative datasets and model outputs” |
| `tables/` | Source values and manuscript tables | Author-generated analysis-ready derivatives and numerical outputs | “Derived tabular outputs” |

No new primary/original dataset was collected or generated for this study.
The GBD export must not be attributed to the authors as an original dataset.
The term “standardized dataset,” if required by the submission system, should
refer only to the documented analysis-ready derivative files, not to the raw
GBD export and not specifically to age-standardised rates.

## Code classification

| Location | Contents | Correct metadata description |
|---|---|---|
| `scripts/legacy/code_extracted_from_shiny.R` | Verbatim study-specific functions extracted from the original Shiny workflow, including original local-path assumptions | “Verbatim study-specific analysis functions retained for provenance” |
| `scripts/00_*.R` through `scripts/09_*.R` | Validated, repository-relative scripts organised for reproducibility | “Revised portable author-generated reproducibility code” |
| `run_all.R` | Repository execution entry point | “Author-generated workflow runner” |
| `renv.lock` and `software/` | Dependency lockfile and environment records | “Computational-environment metadata” |

The complete Shiny application and its full 129 MB workspace are not included.
Accordingly, neither the manuscript nor submission metadata should state that
the “complete original Shiny application” has been deposited. The repository
does provide the exact study-specific functions extracted from that workflow
and the portable scripts required to reproduce the reported analyses.

## Licensing and attribution

- The repository MIT license applies only to author-written code.
- The IHME GBD export and any IHME-derived inputs remain subject to the
  applicable IHME terms and citation requirements described in `DATA_USE.md`.
- Derived files should cite both the associated manuscript and the underlying
  IHME GBD source.

## Recommended repository description

> Reproducibility materials for a secondary analysis of IHME GBD 2023 data on
> low physical activity–attributable cardiovascular burden in China. The
> repository contains the exact unmodified study-specific GBD export,
> documented query settings, study-specific auxiliary inputs, author-generated
> analysis-ready derivative datasets, verbatim extracted study functions, and
> revised portable R scripts for all reported tables and figures.
