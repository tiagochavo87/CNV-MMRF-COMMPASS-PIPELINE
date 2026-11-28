# Changelog

## 18.0.0 — 2026-11-28
Analysis of one sample per patient, supporting the BMC Bioinformatics manuscript. The V17 notebook is unchanged.

### Changed
- Cohort: one segment file per patient (908 patients; 907 in survival analyses, 879 with valid ISS). The V17 run
  pooled the 1,010 GDC files, so the 83 patients with 2–5 files had inflated breakpoint burden.
- `manuscript_tables/` split into `v18/` (numbers in the manuscript) and `v17/` (superseded run, moved unchanged).
- `README.md` and `docs/MANUSCRIPT_MAP.md` updated to the V27 numbering of tables and figures.

### Added
- `data/selection_one_sample_per_patient_908.tsv`: the file chosen for each patient.
- `scripts/v18/cohort/`: filtering of the consolidated segment tables to the selected files.
- `scripts/v18/pipeline/`: notebook runner outside Colab, complementary-analysis runner, Table 3 and gene-level loss.
- `scripts/v18/sensitivity/`: 1q32.1 artifact test, 1q gain in unique sequence, pooled-file and baseline-only checks.
- `scripts/v18/tables/`: Supplementary Table S9 (Schoenfeld, RMST, Firth) and Supplementary Table S11 (eight genes).
- `scripts/v18/figures/`: Figures 1–4 and Supplementary Figures S1, S2, S8–S12, including the artifact ideogram (S12).
- `scripts/v18/reanalysis/`: sex-adjusted models, bootstrap C-index and artifact sensitivity as run on V18
  (Supplementary Tables S6–S8).
- `scripts/v18/audit/`: independent recalculation of the audited numbers.
- Every V18 script has an English header (manuscript item, inputs, outputs, usage); result tables in
  `manuscript_tables/v18/` use English column names matching the scripts.
- Hard-coded local paths replaced by the `COMMPASS_ROOT` environment variable; `scripts/v18/README.md` describes
  the expected folder layout and run order.

## 17.1.0 — 2026-09-26
Post-pipeline analyses added during manuscript revision. The V17 notebook is unchanged.

### Added
- `scripts/config.py`: shared paths (overridable by environment variables) and data loading.
- `scripts/reanalysis/01_sex_adjusted_models.py`: Cox models with sex included (full cohort, nested ISS models,
  interactions, sex-stratified estimates, threshold sensitivity, 1q32.1).
- `scripts/reanalysis/02_bootstrap_cindex_optimism.py`: Harrell optimism correction of the C-index with the BP_total
  cutpoint re-selected in each replicate.
- `scripts/reanalysis/03_artifact_sensitivity.py`: BP_total after removing 8p23.1 segmental-duplication blocks,
  breakpoints shared by ≥ 50 patients, homozygous deletions < 10 kb and chromosomes X/Y.
- `scripts/reanalysis/04_sex_metrics_autosomes.py`: hotspot metrics by sex on all chromosomes vs autosomes.
- `scripts/complementary/`: cluster structure and stability, cluster region profile, genome-wide cluster signature,
  del(2q13) x ISS.
- `scripts/figures/make_manuscript_figures.py` and `circos_figure2.R`.
- `manuscript_tables/`, `docs/REANALYSIS.md`, `docs/MANUSCRIPT_MAP.md`, `CHANGELOG.md`, `.gitignore`.

### Fixed (reporting)
- Sex covariate missing from the HRD / non-linearity / sensitivity models of the V17 run (see README, "Known issue").
- LRT for the full model: the V17 value (χ² = 10.84, df = 2) compared M5 with ISS + age, not with ISS alone.
- Metric-level Cox table (`cox_results_breakpoints_hotspots.tsv`) is adjusted for age and sex, not univariate.

## 17.0.0 — 2026-06-12
Initial public release of the V17 notebook.
