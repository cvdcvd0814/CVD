# Reviewer response: submission metadata for datasets and code

## Reviewer comment addressed

> “Revision of the submission metadata concerning standardized datasets and
> original code.”

## Point-by-point response for the response letter

**Response:** We thank the reviewer for identifying the need to clarify the
dataset and code metadata. We revised the submission metadata and repository
documentation so that source data, author-generated derivative datasets, and
the two forms of analysis code are reported separately and accurately.

1. **Source versus original dataset.** The exact GBD Results Tool CSV is now
   identified as an unmodified secondary-data export from IHME, not as an
   original dataset created by the authors. Because this was a secondary-data
   study, the submission field asking whether a new original/primary dataset
   was generated has been changed to **No**.

2. **Standardized or analysis-ready datasets.** The processed files in
   `data/derived/` and `tables/` are now identified as author-generated
   analysis-ready derivative datasets and numerical outputs based on the cited
   GBD export and documented auxiliary inputs. In this metadata context,
   “standardized dataset” denotes a structured analysis-ready dataset and does
   not mean an age-standardized epidemiological rate.

3. **Original code.** The code metadata now distinguishes (i) the verbatim
   study-specific functions extracted from the original Shiny workflow and
   retained in `scripts/legacy/code_extracted_from_shiny.R` for provenance from
   (ii) the revised repository-relative scripts used to reproduce all reported
   tables and figures. We no longer describe the repository as containing the
   complete original Shiny application, because the complete application and
   its full workspace are not deposited.

4. **Repository documentation and licensing.** We added
   `DATA_AND_CODE_PROVENANCE.md` and `SUBMISSION_METADATA_TEMPLATE.md`, revised
   the README, data-use notice, upload checklist, and reproducibility response,
   and clarified that the MIT license applies only to author-written code,
   whereas the GBD data remain subject to applicable IHME terms.

These revisions affect only the reporting and metadata classification of the
deposited resources; they do not change the analyses, numerical results,
tables, or figures.

## Concise response if the journal requires one paragraph

> Thank you for this comment. We revised the submission metadata to distinguish
> the exact unmodified IHME GBD export (secondary source data) from the
> author-generated analysis-ready derivative datasets and outputs. We now mark
> “new original/primary dataset generated” as No and “processed/standardized
> analysis dataset available” as Yes, with its GBD-derived provenance stated
> explicitly. We also distinguish the verbatim study-specific functions
> extracted from the original Shiny workflow from the revised portable scripts
> used to reproduce the analyses, and no longer state that the complete Shiny
> application has been deposited. The README, provenance statement, data-use
> notice, licensing statement, and repository metadata have been revised
> accordingly. These metadata changes do not alter any analysis or result.

## Text to add or replace in the manuscript

### Data and code availability

> **Data and code availability.** This study was a secondary analysis and did
> not generate a new primary/original dataset. The repository at
> https://github.com/cvdcvd0814/CVD
> contains the exact unmodified study-specific IHME GBD 2023 Results Tool
> export; complete query metadata; study-specific auxiliary inputs;
> author-generated analysis-ready derivative datasets and numerical outputs;
> verbatim study-specific analysis functions extracted from the original Shiny
> workflow; and revised portable R scripts used to reproduce all reported
> tables and figures. The extracted legacy functions are provided for
> provenance and do not constitute the complete Shiny application. The MIT
> license applies only to author-written code; the GBD data remain subject to
> applicable IHME terms. The version corresponding to this manuscript is
> archived at [Zenodo DOI, if applicable].

## Submission-system entries to use

- **New original/primary dataset generated:** No.
- **Standardized/processed analysis dataset available:** Yes —
  author-generated analysis-ready derivative datasets based on the cited IHME
  GBD 2023 export and documented auxiliary inputs.
- **Original analysis code available:** Yes — verbatim study-specific
  functions extracted from the original Shiny workflow and revised portable R
  reproducibility scripts are deposited.
- **Complete original Shiny software/application available:** No; do not select
  this option unless the full application is separately deposited.
- **Resource type:** Dataset and software/code.
- **License/terms:** MIT for author-written code only; IHME terms for GBD data.

## 作者操作说明

1. 本条回复只处理审稿意见的后半句，不讨论 age-specific 与
   age-standardized rate 的术语修改。
2. 投稿系统若问“是否产生原创数据集”，选择 **No**；本研究使用的是
   GBD 二手数据。
3. 若问“是否提供标准化/处理后数据集”，选择 **Yes**，但必须写明它们是
   基于 GBD 和辅助人口输入形成的 analysis-ready derivative datasets。
4. 若问“是否提供 original code”，选择 **Yes**，并使用上面的限定性说明；
   不要声称上传了完整 Shiny app。
5. GitHub 地址已填写为 `https://github.com/cvdcvd0814/CVD`；如创建 Zenodo
   归档，再将 `[Zenodo DOI]` 替换为正式 DOI。
