# Reviewer response: reproducibility and GitHub repository

## Reviewer comment

> “Improved reproducibility through provision of the exact extracted GBD dataset, query settings, analysis code, software and package versions, and scripts used to generate all tables and figures through GitHub repository.”

## Point-by-point response for the response letter

**Response:** We thank the reviewer for this important recommendation. We have created a structured GitHub repository containing the exact study-specific GBD export, complete query settings, auxiliary population inputs, verbatim study-specific functions extracted from the original Shiny workflow, revised portable reproducibility code, software and package versions, scripts for every table and figure, derived numerical results, and validation outputs. The exact GBD export is identified as secondary source data rather than an original dataset created by the authors, and the repository does not claim to contain the complete Shiny application. The repository is available at **https://github.com/cvdcvd0814/CVD** and the archived release is available at **[AUTHOR TO INSERT ZENODO DOI, if applicable]**. The specific additions are described below.

### 1. Exact extracted GBD dataset

**Response:** The unmodified file downloaded for this analysis has been deposited as:

`data/raw/IHME-GBD_2023_DATA-f52a0ca2-1.csv`

It contains 25,704 rows and 18 fields, including the GBD point estimate and lower and upper 95% uncertainty bounds. Its SHA-256 checksum is:

`f9c2a56ba08c3cccaad54da92ced24a2784a99871bf838cdf74e0a43ab17c6f9`

This checksum permits verification that the repository copy is identical to the analysis file. The data-use notice and required IHME attribution are provided in `DATA_USE.md`.

### 2. Complete GBD query settings

**Response:** We added `data/gbd_query_settings.csv`, which records every selected dimension and its identifier. The query was for GBD 2023; China (location_id 6); 1990–2023; male, female, and both sexes; low physical activity (rei_id 125); cardiovascular diseases, ischaemic heart disease, stroke, and lower-extremity peripheral arterial disease; deaths and DALYs; numbers and rates; ages 25–29 through 95+, All ages, and Age-standardized. A field-level dictionary for the exported CSV is provided in `data/data_dictionary.csv`.

The IHME export does not encode the download date. We have therefore identified this field as requiring confirmation from the original IHME download receipt rather than assigning an unverified date.

### 3. Population and age-standardisation inputs

**Response:** The original Shiny workspace was 129 MB and contained millions of records unrelated to this study, exceeding GitHub's 100 MB single-file limit. We therefore exported the exact study-specific records used in the analyses:

- `population_gbd2023_china_both_1990_2023.csv` for the decomposition analysis;
- `population_forecast_china_both_1990_2035.csv` for BAPC exposure and forecasting;
- `age_standard_weights_source.csv` for the standard population weights; and
- `age_lookup.csv` for age ordering and labels.

The one-time extraction script is retained as `scripts/00_extract_auxiliary_data.R`, and the auxiliary files have SHA-256 checksums. Ordinary users can therefore reproduce the study without the large Shiny workspace.

### 4. Legacy study functions and portable analysis code

**Response:** The study-specific functions extracted from the original Shiny workflow are preserved verbatim in `scripts/legacy/code_extracted_from_shiny.R` as a provenance record. This file is not the complete original Shiny application. Because the extracted functions contained local absolute paths and depended on the complete Shiny session, we additionally provided revised, portable, repository-relative scripts. Each script checks its required inputs and writes its numerical and graphical outputs to documented locations. No local usernames or machine-specific paths are required.

### 5. Scripts for all tables and figures

**Response:** The repository now includes the following explicit script-to-output mapping:

| Script | Output |
|---|---|
| `01_figure1_burden_2023.R` | Figure 1 and its exact source values |
| `02_figure2_joinpoint_cvd.R` | Figure 2, APC/AAPC estimates, and fitted values |
| `03_figure3_age_sex_pyramid.R` | Figure 3 and age–sex source values |
| `04_figure4_decomposition.R` | Figure 4 and the complete decomposition table |
| `05_bapc_forecasts_and_figure5.R` | Figure 5, corresponding supplementary BAPC figures, and age-specific forecasts |
| `06_bapc_temporal_validation.R` | temporal validation predictions, metrics, and validation figure |
| `07_table_burden_1990_2023.R` | 1990/2023 burden table with 95% uncertainty intervals |
| `08_capture_software_environment.R` | package-version table and `sessionInfo()` |

The command `Rscript run_all.R` regenerates the complete analysis. `Rscript run_all.R --skip-bapc` provides a faster check of all non-BAPC analyses.

### 6. Software and package versions

**Response:** The final portable repository rerun records R 4.5.0 and the complete dependency set in `renv.lock`. The principal packages were BAPC 0.0.36, INLA 24.12.11, data.table 1.17.0, dplyr 1.1.4, tidyr 1.3.1, ggplot2 3.5.2, patchwork 1.3.0, scales 1.3.0, and segmented 2.1.4. The full package list and operating-system information are provided in `software/package_versions.csv` and `software/sessionInfo.txt`. Users can restore the environment with `renv::restore()`. These versions should be stated as the final analysis environment only if the revised manuscript uses the regenerated repository outputs; otherwise, the original analysis versions must be reported separately and must not be replaced by the validation environment.

### 7. Reproducibility checks

**Response:** `scripts/00_validate_inputs.R` verifies the complete GBD query dimensions, 25,704-row count, identifiers, missingness in required fields, and population age–year grids before analysis begins. `checksums.sha256` verifies repository files. We reran the portable scripts after removing dependence on the original Shiny workspace. The decomposition components reproduced with a maximum absolute additivity residual of (3.5\times10^{-10}), and the BAPC forecast and five-year temporal validation scripts completed using the prespecified model without silent fallback to package defaults.

### 8. Documentation and access

**Response:** The repository root `README.md` describes the data, query, directory structure, installation, execution order, script-to-output mapping, BAPC implementation, forecast uncertainty, data-use restrictions, and known population-provenance limitation. Published figures are retained in `figures/published/`, while regenerated, corrected, and validation figures are stored separately to avoid ambiguity.

---

## Text to add to the manuscript

### Methods — Data source and query

> Data were downloaded from the IHME GBD Results Tool using the following query: GBD 2023; China; 1990–2023; male, female, and both sexes; low physical activity; cardiovascular diseases, ischaemic heart disease, stroke, and lower-extremity peripheral arterial disease; deaths and DALYs; numbers and rates; ages 25–29 through 95+, All ages, and Age-standardized. The exact unmodified export, dimension identifiers, query settings, field dictionary, and SHA-256 checksum are available in the accompanying GitHub repository (https://github.com/cvdcvd0814/CVD).

### Methods — Statistical analysis and reproducibility

> All analyses were performed in R 4.5.0. The principal packages were BAPC 0.0.36, INLA 24.12.11, data.table 1.17.0, dplyr 1.1.4, tidyr 1.3.1, ggplot2 3.5.2, patchwork 1.3.0, scales 1.3.0, and segmented 2.1.4. A complete `renv.lock`, `sessionInfo()` record, portable scripts for every table and figure, derived numerical outputs, and a single execution script are available at [GitHub URL; archived DOI].

### Data and code availability

> **Data and code availability.** This secondary-data study did not create a new primary/original dataset. The repository at https://github.com/cvdcvd0814/CVD contains the exact unmodified study-specific GBD Results Tool export; complete query settings and identifiers; study-specific auxiliary population inputs; author-generated analysis-ready derivative datasets and numerical outputs; verbatim study-specific functions extracted from the original Shiny workflow; revised portable scripts for all tables and figures; and the recorded software environment. The extracted legacy functions are provided for provenance and do not constitute the complete Shiny application. The version corresponding to this manuscript is archived at [Zenodo DOI]. The raw GBD export has SHA-256 checksum `f9c2a56ba08c3cccaad54da92ced24a2784a99871bf838cdf74e0a43ab17c6f9`. The MIT license applies only to author-written code; IHME data remain subject to the applicable IHME terms and must be cited accordingly.

### Supplementary Methods — Repository execution

> The repository can be reproduced from its root directory using `renv::restore()` followed by `Rscript run_all.R`. Input validation is performed before analysis. The script-to-output map and expected output locations are documented in the repository README. A computationally shorter check excluding BAPC model fitting can be run using `Rscript run_all.R --skip-bapc`.

---

## 作者上传前必须替换或确认的内容

1. 确认正式仓库地址为 `https://github.com/cvdcvd0814/CVD`，并确保审稿人可以访问。
2. 建议在 GitHub 创建 `v1.0.0` release，并连接 Zenodo 获得永久 DOI；之后补入 DOI。
3. 从 IHME 原始下载记录核实并填写 `data/gbd_query_settings.csv` 中的下载日期。
4. 核实 GBD 2023 Results 的正式推荐引用年份。
5. 核实 `population_forecast_china_both_1990_2035.csv` 对应的人口预测数据集、reference scenario 和下载日期。
6. 如果期刊采用双盲审稿，检查 GitHub 用户名、commit 作者和 README 是否会暴露作者身份；必要时先使用匿名审稿链接。
7. 只有在修订稿采用本仓库重新生成的图表和数值时，才能把 R 4.5.0/BAPC 0.0.36/INLA 24.12.11 写成最终分析环境；否则必须分别报告原分析环境和复核环境。
