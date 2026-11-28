# CNV Pipeline — MMRF CoMMpass (GDC)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24633885.svg)](https://doi.org/10.5281/zenodo.24633885)

Reproducible pipeline for the processing and downstream analysis of somatic copy-number segments from the
**MMRF CoMMpass** cohort (NCI Genomic Data Commons), supporting the manuscript
*"Multi-resolution analysis of tumor copy-number segments in 908 multiple myeloma patients separates prognostic
alterations from recurrent artifacts"* (submitted to BMC Bioinformatics).

> **Current analysis: one sample per patient (release 18.0.0).** The GDC release has 1,010 segment files from
> 908 patients; 83 patients have 2–5 files (serial or peripheral-blood samples). The V17 run pooled all files, which
> inflated breakpoint burden in those patients. All numbers in the manuscript come from the V18 run, in which each
> patient contributes one file (earliest visit; bone marrow before peripheral blood; ties broken by file name):
> 908 patients, 598,693 high-confidence segments, 907 patients in the survival analyses (MMRF_1994 has a negative
> follow-up time) and 879 with a valid ISS stage. The scripts for that run are in `scripts/v18/` (see
> `scripts/v18/README.md`) and its result tables in `manuscript_tables/v18/`. The V17 notebook is unchanged and is
> run on the selected files through `scripts/v18/pipeline/run_pipeline.py`. Files under `manuscript_tables/v17/`
> and `scripts/reanalysis/` document the superseded V17 run; the V18 versions are in `scripts/v18/reanalysis/`.

The repository has two layers:

1. **Main pipeline** — `CNV_MMRF_COMMPASS_V17_Rodado.ipynb` (run `20260123_154712`): GDC download, QC, copy-number
   classification, recurrence at three resolutions, breakpoint and hotspot metrics, clinical integration, survival
   models, clustering and predictive modules. See `docs/NOTEBOOK_MAP.md` and `docs/PIPELINE_OVERVIEW.md`.
2. **Post-pipeline scripts** — `scripts/`: analyses added during manuscript revision that read the notebook outputs
   (sex-adjusted survival models, bootstrap optimism correction of the C-index, artifact-filter sensitivity, sex
   comparison on autosomes), complementary cluster and 2q13 analyses, and the manuscript figures.
   See `docs/REANALYSIS.md`.

`docs/MANUSCRIPT_MAP.md` maps every table and figure of the manuscript and supplement to the file and script that
produce it. Small result tables used in the manuscript are versioned in `manuscript_tables/`.

## Repository layout

```text
.
├── CNV_MMRF_COMMPASS_V17_Rodado.ipynb      main pipeline (V17)
├── scripts/
│   ├── config.py                            paths and shared data loading
│   ├── reanalysis/
│   │   ├── 01_sex_adjusted_models.py        Cox models with sex; LRTs; threshold sensitivity; 1q32.1
│   │   ├── 02_bootstrap_cindex_optimism.py  optimism-corrected C-index (cutpoint re-selected per replicate)
│   │   ├── 03_artifact_sensitivity.py       BP_total after removing artifact-prone breakpoints
│   │   └── 04_sex_metrics_autosomes.py      hotspot metrics by sex, all chromosomes vs autosomes
│   ├── complementary/                       cluster structure/profile, genome-wide signature, del(2q13) x ISS
│   └── figures/
│       ├── make_manuscript_figures.py       Figures 3–5 and Supplementary Figures S6, S8–S13
│       └── circos_figure2.R                 Figure 2 (circos)
├── scripts/v18/                             one-sample-per-patient run, V20 figures, Tables S9/S11, Fig S12
├── data/                                    selection of one file per patient (908)
├── manuscript_tables/{v18,v17}/             small TSV outputs (v18 = manuscript numbers)
├── docs/                                    notebook map, pipeline overview, reanalysis notes, manuscript map
├── requirements.txt
├── CHANGELOG.md
├── CITATION.cff
└── LICENSE
```

The supplementary tumor suppressor gene analysis lives in a separate repository:
https://github.com/tiagochavo87/TSG-SUPPLEMENTARY-CODE

## Reproducing the manuscript results

For the current manuscript (one sample per patient), follow the run order in `scripts/v18/README.md`; every
script there names the table or figure it produces, and `docs/MANUSCRIPT_MAP.md` maps each item to its source.
The commands below reproduce the earlier V17 run (all 1,010 files).

```bash
python -m venv .venv && source .venv/bin/activate      # Windows: .venv\Scripts\Activate.ps1
pip install -r requirements.txt

# 1) run the notebook top to bottom; it writes outputs/run_<RUN_ID>/{raw,processed,results,logs}
# 2) post-pipeline scripts (default paths point to outputs/run_20260123_154712)
export COMMPASS_RESULTS=outputs/run_20260123_154712/results      # optional overrides
export COMMPASS_PROCESSED=outputs/run_20260123_154712/processed
python scripts/reanalysis/01_sex_adjusted_models.py
for s in 1 2 3 4; do SEED=$s NB=50 python scripts/reanalysis/02_bootstrap_cindex_optimism.py; done
AGG=1 python scripts/reanalysis/02_bootstrap_cindex_optimism.py
python scripts/reanalysis/03_artifact_sensitivity.py
python scripts/reanalysis/04_sex_metrics_autosomes.py
python scripts/figures/make_manuscript_figures.py
```

Post-pipeline outputs go to `outputs/post_pipeline/`. The bootstrap blocks used in the manuscript (200 replicates,
seeds 1–5) are in `manuscript_tables/v18/bootstrap_blocks.jsonl` (V17: `manuscript_tables/v17/`); copy that file to
`outputs/post_pipeline/bootstrap_cindex/` and run with `AGG=1` to reproduce the published numbers exactly.

The complementary scripts expect their input files in the same folder as the script: copy them into the notebook
`results/` folder (together with `combined_cnvs_filtrado_somatica.txt` and `cytoBand_hg38.tsv`) and run them there.
`circos_figure2.R` reads from a `results/` folder set in `BASE`.

## Known issue in the V17 notebook run

In the HRD, non-linearity and sensitivity sections of the V17 run, the clinical table carried `demographic.gender`
but not `sex`, so models labelled "adjusted for age and sex" (including the full ISS model M5) were adjusted for age
only. The notebook is kept unchanged as the record of the original run; corrected estimates, with sex included,
come from `scripts/reanalysis/01_sex_adjusted_models.py` (V17) and `scripts/v18/reanalysis/sex_adjusted_models.py`
(V18, the version reported in the current manuscript). Models in the
earlier sections (metric-level Cox, recurrent-segment Cox) did include sex. Details in `docs/REANALYSIS.md`.

## Data

Open-access copy-number segment files (`*_wgs_gdc_realn.cr.igv.reheader.seg.txt`, 1,010 files from 908 patients
with linked clinical data) and clinical tables from the GDC `MMRF-COMMPASS` project. The file chosen for each patient
is listed in `data/selection_one_sample_per_patient_908.tsv` (GDC file name, file UUID, participant, aliquot, visit,
tissue). Some CoMMpass resources are controlled-access depending on
source and release; ensure your use complies with the terms of the data provider. Raw and processed data are not
redistributed here.

## Analysis principles

- Participant linkage through GDC metadata joins, not filename guessing.
- One canonical copy-number dataframe for all downstream analyses.
- No synthetic data and no imputation of clinical covariates.
- Multiple recurrence representations (exact interval, cytoband, 1 Mb bin).
- Intermediate tables exported for auditing.

## AI assistance

Claude (Anthropic) was used as a programming and writing assistant, under the authors' direction, to develop, debug
and document analysis scripts (including the post-pipeline sensitivity and validation analyses) and to generate
figures from those scripts. It did not generate or modify data. All analytical choices, interpretations and
conclusions are the authors'; the authors reviewed every script and checked all reported numbers against the
pipeline outputs.

## Citation and license

Archived version 18.0.0: https://doi.org/10.5281/zenodo.24633885 (all versions: https://doi.org/10.5281/zenodo.24633884).
Cite the software record in `CITATION.cff`. MIT License.
