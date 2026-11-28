# V18 run: one sample per patient

Scripts behind the numbers, tables and figures of the BMC Bioinformatics manuscript (cohort of 908 patients,
907 in survival analyses, 879 with valid ISS). They were written during the manuscript revision (November 2026)
and are kept as run, except that hard-coded local paths were replaced by the `COMMPASS_ROOT` environment variable.

## Expected folder layout

`COMMPASS_ROOT` points to a local working folder with this structure (input data are not distributed here):

```text
$COMMPASS_ROOT/
├── 03_dados_processados/
│   ├── combined_cnvs.txt, combined_cnvs_classified_adjusted.tsv, combined_cnvs_filtrado_somatica.txt   (V17 tables, 1,010 files)
│   ├── cytoBand_hg38.tsv
│   └── entradas_externas/   Cosmic_CancerGeneCensus_v104_GRCh38.tsv.gz (COSMIC licence), MMRF-Commpass_somaticmutations_all.xlsx (GDC)
├── V18_uma_amostra_por_paciente/
│   ├── 01_entrada/            selecao_amostras_908.tsv (= data/selection_one_sample_per_patient_908.tsv) and the filtered tables
│   ├── 05_resultados_pipeline/results/   notebook outputs of the V18 run
│   ├── 03_resultados_preliminares/1q32_V18/patient_features_1q.tsv   (from sensitivity/test_1q32_artifact.py)
│   └── 08_complementares/tsg_corrigido_907/   tumor suppressor gene outputs (TSG-SUPPLEMENTARY-CODE, run on 907 patients)
└── V19_5_figuras/Fig4_forest_data.tsv   (written by figures/fig3_fig4_km_forest.py)
```

Folder names are in Portuguese because they are the names of the original working folders.

## Run order

1. `cohort/select_one_sample_per_patient.py`: filters the three consolidated segment tables to the file listed for
   each patient in the selection table (earliest visit; bone marrow before peripheral blood; ties by file name).
2. `pipeline/run_pipeline.py`: runs the unchanged V17 notebook cell by cell outside Colab on the filtered segment
   table (GDC listing, download and raw clinical cells are replaced by reading local files).
3. `reanalysis/`: `sex_adjusted_models.py` (Supplementary Table S7 and the LRTs of S8),
   `bootstrap_cindex_optimism.py` (optimism-corrected C-index, S8) and `artifact_sensitivity.py` (S6). These are the
   scripts that produced the V18 numbers; paths are set by environment variables in `reanalysis/_paths.py`.
   `scripts/figures/make_manuscript_figures.py` (repository root), with `COMMPASS_RESULTS` / `COMMPASS_PROCESSED`
   pointing to the V18 run, draws Supplementary Figures S5–S7. The scripts in `scripts/reanalysis/` (repository root)
   are the V17 versions and give different column names; they are not the source of the V18 tables.
4. `pipeline/run_complementary.sh`: cluster, 2q13 and karyotype analyses and the tumor suppressor gene scripts on the
   V18 run. `pipeline/cytoband_instability_table3.py` (Table 3) and `pipeline/gene_loss_frequency.py` (loss frequency
   per gene at 13q, 17p, 1p and 1q).
5. `sensitivity/`: 1q32.1 artifact test (also writes `patient_features_1q.tsv`), 1q gain in unique sequence, BP_total
   with pooled files, baseline-visit-only reanalysis.
6. `tables/`: Supplementary Table S9 (`tableS9_ph_diagnostics.py`, then `tableS9_ph_rmst.py`, then
   `tableS9_firth.R`, which needs the R package `coxphf`) and Supplementary Table S11 (`tableS11_eight_genes.py`).
7. `figures/`: Figures 1–4 and Supplementary Figures S1, S2, S8–S12 (see `docs/MANUSCRIPT_MAP.md`).
8. `audit/recalc_audit_v20.py`: independent recalculation of the numbers checked in the V20 audit (Table 1 and
   others).

## Notes

- Every script starts with a header giving the manuscript item it produces, its inputs, outputs and usage.

- `figures/figS12_artifact_ideogram.py` was run as consecutive notebook cells. It reads the classified V18 segment
  table and three public reference files in `../ref/` (GIAB v3.3 segmental duplications, ENCODE blacklist v2, UCSC
  refGene), listed in its header.
- `tables/tableS9_ph_rmst.py` and `figures/fig3_fig4_km_forest.py` read `model_data_907.tsv` / `model_data_907b.tsv`,
  patient-level tables written by the previous step in the working directory. They are not distributed.
- `pipeline/cytoband_instability_table3.py` expects run folders `run_v17/` and `run_v18/` in the working directory.
- Result tables cited in the manuscript are in `manuscript_tables/v18/`.
