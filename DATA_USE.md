# Data use and attribution

The file `data/raw/IHME-GBD_2023_DATA-f52a0ca2-1.csv` is an exact export from
the IHME Global Burden of Disease Results Tool. The auxiliary population files
are study-specific extracts from data objects used by the original Shiny
analysis.

For metadata purposes, the raw export is secondary source data and must not be
described as a new or original dataset created by the study authors. Files in
`data/derived/` and `tables/` are author-generated, analysis-ready derivatives
or numerical outputs based on the cited source data and auxiliary inputs.

IHME data are not covered by this repository's MIT software license. Users must
comply with the applicable IHME Free-of-Charge Non-Commercial User Agreement
and Terms and Conditions:

- https://www.healthdata.org/about/ihme-free-charge-non-commercial-user-agreement
- https://www.healthdata.org/about/terms-and-conditions

Suggested attribution for the results source:

> Global Burden of Disease Collaborative Network. Global Burden of Disease
> Study 2023 (GBD 2023) Results. Seattle, United States: Institute for Health
> Metrics and Evaluation (IHME), 2025. Available from
> https://vizhub.healthdata.org/gbd-results/.

The authors should verify the exact release citation and publication year
shown in their original IHME download record before making the repository
public.

See `DATA_AND_CODE_PROVENANCE.md` for a file-level classification and the
distinction between source data, auxiliary inputs, derived datasets, legacy
study functions, and portable reproducibility code.
