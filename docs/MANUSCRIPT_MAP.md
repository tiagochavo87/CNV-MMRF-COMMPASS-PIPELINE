# Manuscript map

Where each table and figure of the manuscript (V7) and the Supplementary Material comes from.
"V17" means notebook `CNV_MMRF_COMMPASS_V17_Rodado.ipynb` (see `NOTEBOOK_MAP.md` for sections).
Figure files from `make_manuscript_figures.py` are written to `outputs/post_pipeline/figures/`.

## Main text

| Item | Content | Source |
|---|---|---|
| Figure 1 | Pipeline overview | Schematic drawn by hand (no script) |
| Table 1 | Clinical and descriptive characteristics | V17 clinical tables; `config.load_clinical()` / `iss_subset()` |
| Table 2 | CNV classes and high-confidence subset | V17 |
| Table 3 | Cytobands with highest instability (8p23.1 removed) | V17 cytoband overlaps; see `REANALYSIS.md` §3 |
| Table 4 | Most affected chromosomes | V17 |
| Table 5 | Recurrence at three resolutions | V17; `manuscript_tables/top10_recurrent_segments_by_segmentid_exact.tsv` |
| Figure 2 | Circos genome-wide architecture | `scripts/figures/circos_figure2.R` |
| Figure 3 | KM by ISS and by BP burden | `make_manuscript_figures.py` → `Fig_KM_ISS_BP` |
| Figure 4 | Nested Cox models vs ISS | `make_manuscript_figures.py` → `Fig_forest_models_ISS`; data from `01_sex_adjusted_models.py` |
| Figure 5 | Apparent vs optimism-corrected C-index | `make_manuscript_figures.py` → `Fig_cindex_comparison`; data from `02_bootstrap_cindex_optimism.py` |

## Supplementary tables

| Item | Content | Source |
|---|---|---|
| S1 | Top 10 recurrent events (exact interval) | V17 → `top10_recurrent_segments_by_segmentid_exact.tsv` |
| S2 | Top 10 cytobands by prevalence | V17 |
| S3 | Top 10 1 Mb windows | V17 |
| S4 | Cox per metric, age + sex | V17 → `cox_results_breakpoints_hotspots.tsv` |
| S5 | Metrics by sex, all vs autosomes | `04_sex_metrics_autosomes.py` → `sex_comparison_all_vs_autosomes.tsv` |
| S6 | Nested Cox models vs ISS | `01_sex_adjusted_models.py` → `cox_all_models_with_sex.tsv` |
| S7 | C-index and LRTs | `01_…` → `lrt_iss_models.tsv`; `02_…` → `cindex_optimism.tsv` |
| S8 | BP_total after artifact filters | `03_artifact_sensitivity.py` → `bp_total_artifact_filters.tsv` |

## Supplementary figures

| Item | Content | Source |
|---|---|---|
| S1 | Prevalence vs recurrence schematic | Hand-drawn |
| S2 | del(2q13) and ISS | `scripts/complementary/del2q13_iss.py` |
| S3 | Spearman between hotspot metrics | V17 (`hotspot_spearman_heatmap`) |
| S4 | Cluster structure and stability | `scripts/complementary/cluster_structure_stability.py` |
| S5 | Genome-wide profile by cluster | `scripts/complementary/cluster_genomewide_signature.py` (region detail: `cluster_region_profile.py`) |
| S6 | OS by cluster | `make_manuscript_figures.py` → `FigS_KM_clusters` |
| S7 | Per-chromosome burden vs clinical variables | V17 (`pearson_corr_cnv_burden_vs_clinical`) |
| S8 | Functional form of BP_total | V17 (`bp_total_cutpoint_search`, `figure_quartile_KM`, `bp_total_spline`) |
| S9 | Sensitivity to classification thresholds | `make_manuscript_figures.py` → `FigS_sensitivity_summary` |
| S10 | BP burden under three schemes | `make_manuscript_figures.py` → `FigS_sensitivity_forest` |
| S11 | BP burden after artifact filters | `make_manuscript_figures.py` → `FigS_artifact_filters` |
| S12 | Hyperdiploidy calls and survival | `make_manuscript_figures.py` → `FigS_hrd_summary` |
| S13 | Hotspot metrics by sex, all vs autosomes | `make_manuscript_figures.py` → `FigS_sex_hotspots_autosomes` |
| S14–S15 | Tumor suppressor genes (N ≈ 995) | Separate TSG analysis (not in this repository) |
