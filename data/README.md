# Input data (not included)

No source or derived data are distributed in this repository. To reproduce the analyses, place the
following two files in this folder.

## 1. `IHME-GBD_2023_DATA-648cc09d-1.csv` (GBD Results Tool export)

Download from the IHME GBD Results Tool (https://vizhub.healthdata.org/gbd-results/) with:

| Dimension | Selection |
|---|---|
| GBD round | GBD 2023 |
| Measure | Deaths; DALYs (Disability-Adjusted Life Years) |
| Metric | Number; Rate |
| Risk | Low physical activity |
| Cause | Cardiovascular diseases; Ischemic heart disease; Ischemic stroke; Lower extremity peripheral arterial disease |
| Location | China; Japan; Republic of Korea |
| Age | 25-29, 30-34, ..., 90-94, 95+ years (five-year groups); 25+ years |
| Sex | Both; Male; Female |
| Year | 1990-2023 (annual) |

GBD does not estimate lower extremity peripheral arterial disease below age 40 years; these age groups
are absent from the export and are set to zero in the analysis.

## 2. `GBD.Rdata`

R workspace with three objects used by the scripts:

- `age_stand`: GBD world standard population (`std_population`; rows 7-21 correspond to 25-29 to 95+ years).
- `population`: GBD population estimates by location, sex, age, and year (`metric_name == "Number"`).
- `GBDpop1990_2100`: IHME population estimates and reference-scenario projections to 2100.

These are IHME population products and are subject to the IHME data use terms; they are not redistributed here.
