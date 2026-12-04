# Low physical activity-attributable ASCVD burden in China, Japan, and the Republic of Korea, 1990-2023

Analysis code, input data and results for the study *Low Physical Activity-Attributable Atherosclerotic
Cardiovascular Disease Burden in China, Japan, and the Republic of Korea, 1990-2023: Four-Factor
Decomposition and Projections to 2035 from the Global Burden of Disease Study 2023*.

The study uses GBD 2023 estimates of deaths and disability-adjusted life years (DALYs) attributable to low
physical activity for atherosclerotic cardiovascular diseases (ASCVD: ischemic heart disease, ischemic
stroke and lower extremity peripheral arterial disease) among adults aged 25 years and older, 1990-2023.

## Analyses

| Script | Analysis | Main outputs |
|---|---|---|
| `R/01_rates_exposure.R` | GBD 2023 standard population weights for ages >=25; 25+ age-standardized rates (ASRs) with 95% UIs; 25+ age-standardized summary exposure value (SEV); all-risk ASCVD burden and attributable share; cross-country rate ratios (Monte Carlo) | `gbd2023_standard_weights_25plus.csv`, `LPA_ASR_PAF_1990_2023_all_locations.csv`, `SEV_summary_1990_2023.csv`, `Total_vs_Attributable_3ASCVD_1990_2023.csv`, `Cross_country_rate_ratios_MC.csv` |
| `R/02_decomposition.R` | Symmetric four-factor Das Gupta decomposition (24 orders; population growth, population aging, risk-deleted rate, physical activity exposure) with Monte Carlo 95% UIs; sensitivity analyses; 1990-2019 and 2019-2023 sub-periods | `decomposition_4factor_*.csv` |
| `R/03_joinpoint.R` | Joinpoint regression of 25+ ASRs (BIC selection), APC and AAPC with full slope covariance; score-test, fixed-K and window-endpoint sensitivity; joinpoint analysis of SEV | `joinpoint_*.csv`, `SEV_joinpoint_AAPC.csv` |
| `R/04_sex_age_crossover.R` | Sustained female-male crossover age (>=40 years) with Monte Carlo distribution; age-specific decomposition of the both-sex ASR in the Republic of Korea (Simpson's paradox) | `sex_age_crossover_40plus_MC.csv`, `Korea_Simpsons_paradox_by_age.csv` |
| `R/05_bapc_projection.R` | Bayesian age-period-cohort (BAPC) projections to 2035 with 95% posterior predictive intervals; hyperprior sensitivity; five-year holdout validation (fit 1990-2018, predict 2019-2023); WHO GAPPA 2030 scenarios | `BAPC_*.csv`, `WHO_GAPPA_2030_scenarios_2024_2035.csv` |
| `R/06_tables.R` | Table 1 and Table 2 (numeric and formatted columns); annual SEV and PAF series | `Table1.csv`, `Table2A_decomposition.csv`, `Table2B_projections.csv`, `SEV_PAF_annual_1990_2023_by_country_sex_cause.csv` |
| `R/07_figures.R` | Figures 1, 2, 3, 5 and eFigures 1-7 | `output/figures/` |
| `R/08_figure4_efigure8.R` | Figure 4 (decomposition) and eFigure 8 (factorization and sub-period sensitivity) | `output/figures/` |
| `R/prepare_inputs.R` | Converts GBD Results Tool exports into the input files | `data/` |

Tables are written to `output/tables/` and figures (PDF, PNG and TIFF, 300 dpi) to `output/figures/`. Result tables of a complete run are included in `output/tables/`; figures are not distributed and are produced by running the code.

### Correspondence with the manuscript

| Manuscript item | Output |
|---|---|
| Table 1 | `Table1.csv` |
| Table 2, Panel A | `Table2A_decomposition.csv` (all strata in `decomposition_4factor_1990_2023.csv`) |
| Table 2, Panel B | `Table2B_projections.csv` |
| Figures 1-5 | `Figure 1` ... `Figure 5` |
| eFigures 1-8 | `eFigure 1` ... `eFigure 8` |
| eTable 1 (alternative standards) | `LPA_ASR_PAF_1990_2023_all_locations.csv`, `gbd2023_standard_weights_25plus.csv` |
| eTable 2 (rate ratios; Simpson's paradox) | `Cross_country_rate_ratios_MC.csv`, `Korea_Simpsons_paradox_by_age.csv` |
| eTables 3-4 (decomposition and sensitivity) | `decomposition_4factor_1990_2023.csv`, `decomposition_4factor_sensitivities.csv`, `decomposition_4factor_periods_1990_2019_2023.csv` |
| eTable 5 (joinpoint) | `joinpoint_segments.csv`, `joinpoint_aapc.csv`, `joinpoint_fixedK_score_sensitivity.csv`, `joinpoint_endpoint_sensitivity.csv` |
| eTable 6 (sex-age crossover) | `sex_age_crossover_40plus_MC.csv` |
| eTables 7-8 (BAPC prior sensitivity and validation) | `BAPC_prior_sensitivity_2035.csv`, `BAPC_validation_metrics.csv` |
| eTable 11 (SEV and PAFs) | `SEV_PAF_annual_1990_2023_by_country_sex_cause.csv` |

## Data

GBD 2023 inputs and the population projections used for 2024-2035 are in `data/`; see
[`data/README.md`](data/README.md) for sources, query parameters, file contents and the IHME terms of use.

## How to run

From the repository root:

```bash
Rscript run_all.R
```

Options: `--data-dir <dir>` and `--output-dir <dir>` change the input and output folders;
`--skip-bapc` reuses existing BAPC outputs (the BAPC step takes about 10 minutes). Individual scripts can be
run in order from the repository root, e.g. `Rscript R/03_joinpoint.R`; later scripts read the tables written
by earlier ones.

Monte Carlo steps use the fixed seed 20261125.

## Software

R 4.2.2 with segmented 2.1.0 (joinpoint), BAPC 0.0.36 and INLA 23.04.24 (projections), ggplot2 4.0.3,
patchwork 1.3.2, gridExtra 2.3 and scales 1.4.0 (figures). The session information of the BAPC run is written to
`output/tables/sessionInfo_BAPC.txt`. INLA is installed from its own repository:

```r
install.packages(c('segmented', 'ggplot2', 'patchwork', 'gridExtra', 'scales'))
install.packages('INLA', repos = c(getOption('repos'), INLA = 'https://inla.r-inla-download.org/R/stable'))
install.packages('BAPC', repos = 'http://R-Forge.R-project.org')
```

BAPC results depend on the INLA version; other versions may give slightly different projections.

## Notes

- Rates are per 100,000 and age-standardized to the GBD 2023 world standard population restricted to
  ages >=25 years (sum of weights 0.55216).
- GBD 95% uncertainty intervals (UIs) are derived from GBD draws; Monte Carlo UIs for rate ratios, SEV
  standardization and the decomposition sample from split-normal distributions fitted to the GBD UIs with
  the correlation assumptions stated in each script. BAPC intervals are 95% posterior predictive intervals
  conditional on GBD point estimates.
- BAPC age-specific posterior predictive SDs: for sparse age groups INLA can return SDs far larger than the
  predicted count. These are capped (see `stabilise_bapc_sd()` in `R/05_bapc_projection.R`) before total-count
  intervals are formed; predicted means and ASR intervals are not affected. In the holdout validation, cells
  with zero observed events and a predicted mean above 100 are set to 0, and relative metrics are not
  reported for series with fewer than 25 observed events in 2019-2023. If an INLA fit fails, that validation
  model is refitted with the BAPC default priors.
- Joinpoint selection: the BIC comparison between 3 and 4 joinpoints for Japan's DALY rate is close, and the
  selected model can change with perturbations of the order of 1e-13 in the input series. `R/03_joinpoint.R`
  therefore rebuilds the series at full precision from the GBD inputs.
