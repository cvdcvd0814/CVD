# Low physical activity–attributable cardiovascular burden in China, 1990–2023

This repository contains the exact study-specific GBD Results Tool export,
query settings, analysis code, auxiliary population inputs, software versions,
derived tables, published figures, and reproducible scripts used to analyse
deaths and DALYs attributable to low physical activity in China.

The repository contains secondary source data and author-generated derivative
datasets; it does **not** represent a newly collected original dataset. Data
and code provenance are defined in `DATA_AND_CODE_PROVENANCE.md`, and wording
for journal and repository metadata is provided in
`SUBMISSION_METADATA_TEMPLATE.md`.

## Reproducibility status

- The original IHME CSV is included unchanged in `data/raw/`.
- Every dimension found in that file is recorded in
  `data/gbd_query_settings.csv`.
- The study-specific functions extracted from the original Shiny workflow are
  preserved verbatim in
  `scripts/legacy/code_extracted_from_shiny.R`.
- Portable scripts use repository-relative paths and do not require the Shiny
  application or its 129 MB workspace.
- The complete Shiny application is not deposited. The legacy file is a
  provenance copy of the functions used for this study, whereas the numbered
  scripts are revised portable reproducibility code.
- The large Shiny workspace was replaced by exact, study-specific population
  and age-standardisation extracts in `data/auxiliary/`.
- Published image files are retained in `figures/published/`; regenerated and
  validation figures are written to `figures/reproduced/` and
  `figures/validation/`.
- SHA-256 checksums are provided in `checksums.sha256`.

## Exact GBD query

| Dimension | Selection |
|---|---|
| GBD release | GBD 2023 |
| Location | China (location_id 6) |
| Years | 1990–2023, annual |
| Sex | Male, Female, Both |
| Risk | Low physical activity (rei_id 125) |
| Causes | Cardiovascular diseases, ischaemic heart disease, stroke, lower-extremity peripheral arterial disease |
| Measures | Deaths; DALYs |
| Metrics | Number; Rate |
| Ages | 25–29 through 95+, All ages, Age-standardized |
| Uncertainty | Point estimate and 95% uncertainty interval (`val`, `lower`, `upper`) |

The exact IDs and labels are in `data/gbd_query_settings.csv`. The original
IHME download date is not embedded in the CSV and must be added from the
authors' download receipt before the repository is made public.

## Repository structure

```text
.
├── data/
│   ├── raw/                 exact IHME export
│   ├── auxiliary/           population and age-standardisation inputs
│   ├── derived/             decomposition, forecast, and validation results
│   ├── data_dictionary.csv
│   └── gbd_query_settings.csv
├── scripts/
│   ├── 00_extract_auxiliary_data.R
│   ├── 01_figure1_burden_2023.R
│   ├── 02_figure2_joinpoint_cvd.R
│   ├── 03_figure3_age_sex_pyramid.R
│   ├── 04_figure4_decomposition.R
│   ├── 05_bapc_forecasts_and_figure5.R
│   ├── 06_bapc_temporal_validation.R
│   ├── 07_table_burden_1990_2023.R
│   ├── 08_capture_software_environment.R
│   └── legacy/
├── figures/
│   ├── published/
│   ├── reproduced/
│   └── validation/
├── tables/
├── software/
├── docs/
├── renv.lock
└── run_all.R
```

## Running the analysis

Use R 4.5.0 and restore the recorded package versions:

```r
install.packages("renv")
renv::restore()
```

Then, from the repository root:

```bash
Rscript run_all.R
```

The BAPC models use INLA and may take several minutes. A quick run of the
descriptive figures, decomposition, and summary table is available with:

```bash
Rscript run_all.R --skip-bapc
```

If INLA cannot be restored automatically, install the recorded release from
the official INLA repository before rerunning `renv::restore()`.

## Script-to-output map

| Script | Main output |
|---|---|
| `01_figure1_burden_2023.R` | `Figure1_reproduced.*`, Figure 1 source values |
| `02_figure2_joinpoint_cvd.R` | `Figure2_reproduced.*`, APC/AAPC and fitted values |
| `03_figure3_age_sex_pyramid.R` | `Figure3_reproduced.*`, age–sex source values |
| `04_figure4_decomposition.R` | corrected Figure 4 and Shapley decomposition table |
| `05_bapc_forecasts_and_figure5.R` | Figure 5/supplementary BAPC panels and forecast CSVs |
| `06_bapc_temporal_validation.R` | five-year hindcast predictions, metrics, and validation figure |
| `07_table_burden_1990_2023.R` | burden estimates with 95% uncertainty intervals |
| `08_capture_software_environment.R` | package versions and `sessionInfo()` |

## Important implementation notes

### Decomposition

The revised decomposition uses a three-factor Shapley decomposition of ageing,
population growth, and epidemiological change. Components add exactly to the
1990–2023 burden difference. The population exposure is the historical GBD
population extract in `population_gbd2023_china_both_1990_2023.csv`.

### BAPC forecasting

The BAPC likelihood is Poisson with population exposure. The prespecified model
uses RW2 age, RW1 period, RW2 cohort, and iid overdispersion components. The
precision priors and all hyperparameters are documented in
`data/derived/bapc_validation/Table_BAPC_model_specification.csv`.

The original Shiny function contained a silent fallback from the prespecified
model to BAPC defaults. Portable scripts intentionally fail rather than change
the period prior without recording it.

The original all-age inset used `BAPC::agestd.proj()` and labelled the result as
a crude number. Because that function returns a standardised projection rather
than the sum of age-specific counts, the corrected script calculates crude
point totals by summing age-specific posterior means. It does not create an
aggregate interval by summing marginal bounds; a valid interval requires the
joint posterior predictive distribution.

### Forecast uncertainty

Age-specific 95% posterior predictive intervals include latent-rate uncertainty
and Poisson sampling variation. They are conditional on GBD point estimates and
the fixed population trajectory; GBD input uncertainty and alternative
population scenarios are not propagated.

## Population provenance requiring author confirmation

The bundled forecast population object did not contain a source URL, release
identifier, scenario label, or download date. The exported values are retained
exactly in `population_forecast_china_both_1990_2035.csv`, but the authors must
verify and add the original population dataset citation before public release.
The source appears consistent with the IHME reference population scenario to
2100; this inference is not a substitute for the original download record.

## Data use

IHME/GBD data are available for non-commercial use subject to IHME terms. See
`DATA_USE.md`. The MIT license in this repository covers author-written code,
not IHME data.

## Data and code classification

| Repository material | Classification for submission metadata |
|---|---|
| `data/raw/` | Exact unmodified export of secondary IHME GBD data; not an author-created original dataset |
| `data/auxiliary/` | Study-specific auxiliary inputs extracted from the original analysis workspace |
| `data/derived/` and `tables/` | Author-generated analysis-ready/derived datasets and numerical outputs |
| `scripts/legacy/code_extracted_from_shiny.R` | Verbatim study-specific functions extracted from the original Shiny workflow; not the complete application |
| Numbered files in `scripts/` and `run_all.R` | Revised, portable, author-generated reproducibility code |

When a submission system asks whether an original dataset was generated, the
appropriate answer is **No** because the study is a secondary analysis of GBD
data. When it asks whether processed or standardised analysis datasets and
original analysis code are available, the appropriate answer is **Yes**, with
the provenance qualifications above.

## Citation

Please cite the associated manuscript and:

> Global Burden of Disease Collaborative Network. Global Burden of Disease
> Study 2023 Results. Seattle, United States: Institute for Health Metrics and
> Evaluation (IHME). Available from https://vizhub.healthdata.org/gbd-results/.

For BAPC methodology:

> Riebler A, Held L. Projecting the future burden of cancer: Bayesian
> age–period–cohort analysis with integrated nested Laplace approximations.
> *Biometrical Journal*. 2017;59:531–549. doi:10.1002/bimj.201500263.
