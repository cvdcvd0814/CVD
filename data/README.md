# Input data

This folder contains the GBD 2023 estimates and population projections used in the analysis, extracted
from IHME tools as described below. They are redistributed for non-commercial research use under the
IHME Free-of-Charge Non-commercial User Agreement. Source: Global Burden of Disease Collaborative Network.
Global Burden of Disease Study 2023 (GBD 2023) Results. Seattle, United States: Institute for Health
Metrics and Evaluation (IHME). The same files can be re-created from IHME with the queries below.

| File | Content |
|---|---|
| `GBD2023_LPA_Attributable_1990_2023.csv.gz` | Deaths and DALYs attributable to low physical activity |
| `GBD2023_Total_Cause_Burden_1990_2023.csv.gz` | All-risk deaths and DALYs for the same causes |
| `GBD2023_LPA_SEV_1990_2023.csv.gz` | Summary exposure value (SEV) of low physical activity |
| `GBD2023_Population_1990_2023.csv.gz` | GBD 2023 population estimates |
| `IHME_Population_Projection_2023_2035.csv` | IHME reference-scenario population projections (BAPC step only) |

## 1. GBD 2023 estimates (GBD Results Tool)

Source: GBD Results Tool, https://vizhub.healthdata.org/gbd-results/ (GBD 2023 round). Export with
**ID columns included**. Common selections for every query:

| Dimension | Selection |
|---|---|
| Location | Global (1), East Asia (5), China (6), Taiwan (Province of China) (8), High-income Asia Pacific (65), Brunei Darussalam (66), Japan (67), Republic of Korea (68), Singapore (69) |
| Sex | Male (1), Female (2), Both (3) |
| Year | 1990-2023, every year |
| Age | 25-29 (10), 30-34 (11), 35-39 (12), 40-44 (13), 45-49 (14), 50-54 (15), 55-59 (16), 60-64 (17), 65-69 (18), 70-74 (19), 75-79 (20), 80-84 (30), 85-89 (31), 90-94 (32), 95+ (235), 25+ (157), All ages (22), Age-standardized (27) |

Query-specific selections:

| Input file | Context | Measure | Metric | Cause / risk |
|---|---|---|---|---|
| Attributable burden | Risk | Deaths (1); DALYs (2) | Number (1); Percent (2); Rate (3) | Risk: Low physical activity (125). Causes: Cardiovascular diseases (491), Ischemic heart disease (493), Ischemic stroke (495), Lower extremity peripheral arterial disease (502) |
| All-risk burden | Cause | Deaths (1); DALYs (2) | Number (1); Rate (3) | Causes 491, 493, 495, 502. The distributed file also holds incidence and prevalence, which the analysis does not use |
| SEV | Risk exposure | Summary exposure value (29) | Rate (3) | Risk: Low physical activity (125) |
| Population | Population | Population (44) | Number (1) | Additional ages for population: <5 (1), 5-9 (6), 10-14 (7), 15-19 (8), 20-24 (9) |

GBD does not estimate lower extremity peripheral arterial disease below age 40 years; these cells are
absent from the exports and are set to zero by the analysis. Only China, Japan and the Republic of Korea
are required at the 5-year age-group level; the other locations are used as benchmarks.

Convert the downloaded exports (CSV or ZIP, any number of files, in one folder) into the input files:

```bash
Rscript R/prepare_inputs.R --raw-dir path/to/gbd_exports --data-dir data
```

The script combines the exports, stops if the same key (measure, location, sex, age, cause, risk, metric,
year) appears with conflicting values, and writes the four `GBD2023_*.csv.gz` files. Estimates are not
modified.

Columns used by the analysis: `measure_id`, `measure_name`, `location_id`, `location_name`, `sex_id`,
`sex_name`, `age_id`, `age_name`, `cause_id`, `cause_name`, `metric_id`, `year`, `val`, `lower`, `upper`.
Rates are per 100,000; percent values are fractions (0-1) as exported by the tool.

## 2. Population projections (BAPC step)

IHME reference-scenario population projections to 2100 (IHME population forecasts, available from the
Global Health Data Exchange, https://ghdx.healthdata.org/). Only the ratio of each projected year to 2023
is used: projected populations for 2024-2035 are the GBD 2023 population in 2023 multiplied by the
age-specific growth of the projection relative to 2023.

Required file `IHME_Population_Projection_2023_2035.csv`: columns `location_id`, `age_id`, `year`, `val`;
both sexes; locations 6, 67, 68; age groups 25-29 to 95+ (GBD age IDs above); years 2023-2035
(585 rows). From a projection table with GBD location and age IDs and a `sex_id` or `sex_name` column:

```bash
Rscript R/prepare_inputs.R --projection path/to/population_projection.csv --data-dir data
```
