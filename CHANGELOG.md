# Changelog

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
