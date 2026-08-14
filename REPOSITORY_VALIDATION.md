# Repository validation report

Validation date: 2026-08-15

- Raw GBD export: 25,704 rows, 18 columns.
- Raw export SHA-256: `f9c2a56ba08c3cccaad54da92ced24a2784a99871bf838cdf74e0a43ab17c6f9`.
- Population grids: complete for all required age–year cells.
- Non-BAPC scripts: executed successfully from the repository root.
- Final BAPC forecasts: eight cause–outcome models completed using the prespecified RW2/RW1/RW2/iid model.
- Temporal validation: eight cause–outcome models and 570 held-out age–year cells completed.
- Decomposition: maximum absolute additivity residual `3.5e-10`.
- Figure files: visually inspected for Figure 1, Figure 2, Figure 3, corrected Figure 4, BAPC Figure 5, and temporal validation.
- Checksum verification: all files listed in `checksums.sha256` passed.
- Repository size: approximately 14 MB.
- Largest file: 4.3 MB; no file approaches GitHub's 100 MB limit.
- Machine-specific absolute paths occur only in the unchanged provenance file `scripts/legacy/code_extracted_from_shiny.R`; all executable portable scripts use repository-relative paths.

The following author-supplied metadata remain intentionally unresolved rather than guessed:

1. Original IHME export download date.
2. Exact citation, release, scenario, and access date for the forecast population object.
3. Final public GitHub URL and optional archived DOI.
