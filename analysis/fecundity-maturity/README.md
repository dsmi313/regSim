# Fecundity and maturity inputs

`derive_presets.R` shows how the fecundity and maturity values in the regSim
species presets were worked out from published studies, and writes
`regSim_fecundity_maturity_sources.xlsx`, which lists every study, every
conversion and the source of each preset value.

- `data/fecundity_studies.csv`: fecundity relationships and relative fecundity as
  reported in each study (units as published).
- `data/kelley_1962_table3.csv`: fish-level weights and egg counts from Kelley (1962).
- `data/maturity_studies.csv`: lengths at 50% maturity and published ogive slopes
  or 10% and 90% maturity lengths.

Run from the repository root: `Rscript analysis/fecundity-maturity/derive_presets.R`.
The script prints the derived values next to the preset values for a check.

`literature_review_workbook.xlsx` is the full literature review behind these
tables: species sheets, FishBase fecundity and maturity records, evidence
screening, site-level maturity scenarios and review notes.
