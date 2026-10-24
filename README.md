# Low physical activity–attributable cardiovascular burden in China, Japan, and the Republic of Korea, 1990–2023, with projections to 2035

Analysis code and methods for the study *Diverging Trends in Low Physical Activity-Attributable
Cardiovascular Disease Burden in China, Japan, and Republic of Korea: Decomposition and
Projections to 2035*.

**This repository contains code and methods only.** No GBD source data, population files, or
derived datasets are distributed. Instructions for obtaining the inputs are in
[`data/README.md`](data/README.md). The statistical methods are described in
[`METHODS.md`](METHODS.md).

## Contents

| Path | Purpose |
|---|---|
| `R/00_paths.R` | Input and output paths (relative to the repository root) |
| `R/01_age_standardization_decomposition.R` | 25+ standard weights; country-specific three-factor decomposition of deaths and DALYs, 1990–2023 (eTable 2) |
| `R/02_joinpoint_function.R` | Joinpoint (log-linear segmented) regression with BIC selection, APC and AAPC |
| `R/03_asr_joinpoint.R` | 25+ age-standardized rates with approximate 95% UIs (Table 1, eTable 1); joinpoint analysis of age-standardized rates |
| `R/04_bapc_asr_forecast.R` | BAPC projections of 25+ age-standardized rates to 2035 |
| `R/05_bapc_temporal_validation.R` | Five-year holdout validation of BAPC (eTable 3) |
| `R/06_figure1_figure2.R` | Figure 1 and Figure 2 |
| `R/07_figure4.R` | Figure 4 (decomposition) |
| `R/08_efigure5.R` | eFigure 5 (temporal validation) |
| `R/09_efigure6.R` | eFigure 6 (age-standardized projections) |
| `run_all.R` | Runs all scripts in order |
| `software/` | R session information |

## How to run

1. Place the two input files described in `data/README.md` in `data/`.
2. From the repository root, run:

```bash
Rscript run_all.R
```

All tables and figures are written to `output/`.

## Software

- Age standardization, decomposition, joinpoint regression, BAPC projections of age-standardized
  rates, and temporal validation: R 4.2.2; segmented 2.1.0; BAPC 0.0.36; INLA 23.04.24; ggplot2.
- BAPC forecasts of age-specific counts: R 4.5.0; BAPC 0.0.36; INLA 24.12.11.

## Data use

GBD estimates are produced by the Institute for Health Metrics and Evaluation (IHME) and are
subject to the IHME data use terms. Users must obtain the data directly from IHME.
