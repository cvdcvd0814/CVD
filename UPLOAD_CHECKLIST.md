# GitHub upload checklist

## Before uploading

- [ ] Confirm that `https://github.com/cvdcvd0814/CVD` is the final public or reviewer-accessible repository URL.
- [ ] Confirm the IHME download date in `data/gbd_query_settings.csv`.
- [ ] Confirm the official GBD 2023 citation year in `DATA_USE.md`.
- [ ] Confirm the population forecast dataset, release, scenario, and access date in `README.md`.
- [ ] Replace “The study authors” in `LICENSE` if the journal requires named copyright holders.
- [ ] Check whether the journal requires anonymous repository access during review.
- [ ] Confirm that the submitted figures/tables are the regenerated repository outputs before describing R 4.5.0 as the final analysis environment.
- [ ] Use `SUBMISSION_METADATA_TEMPLATE.md` when completing the journal, GitHub, or archive metadata.
- [ ] Do **not** identify the IHME GBD export as a new/original dataset created by the authors.
- [ ] Describe `data/derived/` and `tables/` as author-generated analysis-ready/derived datasets and outputs.
- [ ] Describe `scripts/legacy/code_extracted_from_shiny.R` as verbatim extracted study functions, not as the complete original Shiny application.
- [ ] Confirm that the code license is applied only to author-written code and that IHME data remain governed by IHME terms.

## Upload procedure

1. Create a new empty GitHub repository; do not add a separate README or license.
2. Upload the **contents** of this directory so that `README.md` is at repository root.
3. Confirm that `data/raw/IHME-GBD_2023_DATA-f52a0ca2-1.csv` is present.
4. Confirm that GitHub shows no file larger than 100 MB.
5. Create release `v1.0.0` for the resubmitted manuscript.
6. Optionally connect the repository to Zenodo and reserve a DOI.
7. Add the final GitHub URL and DOI to the manuscript and response letter.
8. Copy the final wording from `SUBMISSION_METADATA_TEMPLATE.md` into the submission system and archive record.

## Minimum verification after upload

```bash
git clone YOUR_REPOSITORY_URL
cd low-physical-activity-cvd-china
Rscript scripts/00_validate_inputs.R
shasum -a 256 -c checksums.sha256
```

For a fast analysis check:

```bash
Rscript run_all.R --skip-bapc
```
