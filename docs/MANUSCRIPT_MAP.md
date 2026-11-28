# Manuscript map

Where each table and figure of the BMC Bioinformatics manuscript (V27/V28) and its Supplementary Material comes from.
All items use the V18 run (one sample per patient; N = 908, 907 in survival analyses, 879 with valid ISS).
"Notebook" means `CNV_MMRF_COMMPASS_V17_Rodado.ipynb` run on the selected files with
`scripts/v18/pipeline/run_pipeline.py` (see `NOTEBOOK_MAP.md` for sections). Paths under `v18/` are relative to
`scripts/v18/`. The map for the earlier V7 manuscript (V17 run) is in the git history (release 17.1.0).

## Main text

| Item | Content | Source |
|---|---|---|
| Figure 1 | Pipeline overview with quality-control steps | `v18/figures/fig1_pipeline.py` |
| Figure 2 | Circos, genome-wide architecture (N = 908) | `v18/figures/fig2_circos.R` |
| Figure 3 | KM by ISS and by BP_total > 1128 | `v18/figures/fig3_fig4_km_forest.py` |
| Figure 4 | Nested Cox models M1–M6 (N = 879) | `v18/figures/fig4_forest.py`, data from `fig3_fig4_km_forest.py` → `manuscript_tables/v18/fig4_forest_data.tsv` |
| Table 1 | Clinical characteristics | Notebook clinical tables; recalculated in `v18/audit/recalc_audit_v20.py` |
| Table 2 | CNV classes and high-confidence subset | Notebook |
| Table 3 | Cytobands with highest instability | `v18/pipeline/cytoband_instability_table3.py` → `manuscript_tables/v18/table3_cytoband_instability.tsv` |
| Table 4 | Most affected chromosomes | Notebook |
| Table 5 | Recurrence at three resolutions | Notebook recurrence tables; gene level: `v18/pipeline/gene_loss_frequency.py` → `gene_loss_frequency.tsv` |

## Supplementary tables

| Item | Content | Source |
|---|---|---|
| S1 | Top 10 events by exact interval | Notebook |
| S2 | Top 10 cytobands by prevalence | Notebook |
| S3 | Disease-relevant cytobands by copy-number class | `manuscript_tables/v18/tableS3_relevant_cytobands.tsv` |
| S4 | (A) Top 10 1 Mb windows; (B) windows tested in Cox | Notebook; (B) `manuscript_tables/v18/tableS4B_window_cox.tsv` |
| S5 | Cox per structural-instability metric, age + sex | Notebook (metric-level Cox) |
| S6 | BP_total after artifact filters | `v18/reanalysis/artifact_sensitivity.py` → `bp_total_artifact_filters.tsv` |
| S7 | Nested Cox models vs ISS | `v18/reanalysis/sex_adjusted_models.py` → `cox_all_models_with_sex.tsv` |
| S8 | C-index (optimism-corrected) and LRTs | `v18/reanalysis/bootstrap_cindex_optimism.py` → `cindex_optimism.tsv`, `bootstrap_blocks.jsonl`; `sex_adjusted_models.py` → `lrt_iss_models.tsv` |
| S9 | Proportional hazards, RMST, Firth | `v18/tables/tableS9_ph_diagnostics.py`, `tableS9_ph_rmst.py`, `tableS9_firth.R` → `tableS9_ph_tests*.tsv`, `tableS9B_rmst.tsv` (RMST up to 4 years) |
| S10 | Tumor suppressor genes and survival | TSG-SUPPLEMENTARY-CODE, run on 907 patients |
| S11 | Eight genes (BRCA1, BRCA2, ATM, PALB2, TP53, CDKN2A, KDM1A, DIS3) | `v18/tables/tableS11_eight_genes.py` → `tableS11_eight_genes.tsv` (not yet in the Supplementary Material V27) |

## Supplementary figures

| Item | Content | Source |
|---|---|---|
| S1 | Prevalence vs recurrence schematic | `v18/figures/figS1_prevalence_vs_recurrence.py` |
| S2 | Age vs CNV burden (Pearson) | `v18/figures/figS2_age_correlation.py` |
| S3 | Spearman between hotspot metrics | Notebook (`hotspot_spearman_heatmap`) |
| S4 | del(2q13) and ISS | `scripts/complementary/del2q13_iss.py` (via `v18/pipeline/run_complementary.sh`) |
| S5 | Sensitivity to classification thresholds | `scripts/figures/make_manuscript_figures.py` → `FigS_sensitivity_summary` |
| S6 | BP burden under three schemes | `make_manuscript_figures.py` → `FigS_sensitivity_forest` (`figS6_sensitivity_forest_data.tsv`) |
| S7 | BP burden after artifact filters | `make_manuscript_figures.py` → `FigS_artifact_filters` |
| S8 | Functional form of BP_total | `v18/figures/figS8_functional_form.py` |
| S9 | Hyperdiploidy calls and survival | `v18/figures/figS9_hyperdiploidy.py` |
| S10 | CDKN2C inactivation and survival | `v18/figures/figS10_cdkn2c_km.py` (reads TSG outputs) |
| S11 | LoF mutations in TSGs and secondary deletions | `v18/figures/figS11_lof_cnv_bars.py` (reads TSG outputs) |
| S12 | Probable technical artifacts (genome, 13q14, 1q21) | `v18/figures/figS12_artifact_ideogram.py` |
