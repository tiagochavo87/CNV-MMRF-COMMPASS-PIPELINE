# Reanalysis (version 17.1.0, September 2026)

This document describes the analyses added after notebook V17 (run `20260123_154712`) and why they were needed.
All scripts live in `scripts/reanalysis/` and read the V17 outputs through `scripts/config.py`.

## 1. Sex covariate missing in part of V17

In notebook V17 the `sex` column was not carried into `os_df` in the HRD, nonlinearity and sensitivity sections.
Models described there as "adjusted for age and sex" were in fact adjusted for age only, and the full model (M5)
was ISS + BP_high + HRD + age. Earlier sections (metric-level Cox, recurrent-segment Cox) were not affected.

`01_sex_adjusted_models.py` refits every affected model with sex included.

| Result (N = 880, 170 events) | With sex |
|---|---|
| M5 (ISS + BP_high + HRD + age + sex), C-index | 0.725 |
| BP_high in M5, HR (95% CI) | 1.39 (1.02–1.89), p = 0.036 |
| LRT for BP_high over ISS + HRD + age + sex | χ² = 4.44, p = 0.035 |

Output: `manuscript_tables/cox_all_models_with_sex.tsv`, `manuscript_tables/lrt_iss_models.tsv`.

## 2. Optimism-corrected C-index

`02_bootstrap_cindex_optimism.py` applies Harrell's bootstrap optimism correction (200 replicates). The BP_total
cutpoint is re-selected inside every replicate, so the cutpoint search is part of the validated procedure.
Replicates are written in blocks to `bootstrap_blocks.jsonl` (set `SEED`/`NB`; run with `AGG=1` to aggregate).

| Model | Corrected C-index |
|---|---|
| ISS | 0.680 |
| ISS + BP_high | 0.691 |
| M5 (ISS + BP_high + HRD + age + sex) | 0.716 |
| ΔC from BP_high over ISS + HRD + age + sex | 0.010 (0.001–0.024) |

Output: `manuscript_tables/cindex_optimism.tsv`.

## 3. Sensitivity to artifact-prone breakpoints

`03_artifact_sensitivity.py` recomputes BP_total after removing (A) breakpoints in the 8p23.1 REPD/REPP
segmental duplications (0.9% of breakpoints), (B) breakpoints shared at identical coordinates by 50 or more
patients (34.1%), (C) homozygous deletions shorter than 10 kb (18.9%), (D) chromosomes X and Y (2.8%), and
(E) B + C + D together (46.7%). HR is adjusted for hyperdiploidy, age and sex.
Removing up to 47% of breakpoints leaves the HR per SD of log10(BP_total) at 1.14–1.15.

The 8p23.1 hotspot was dropped from the cytoband table of the manuscript: its breakpoints fall at identical
coordinates in hundreds of patients, which is the signature of a segmental-duplication artifact.

Output: `manuscript_tables/bp_total_artifact_filters.tsv`.

## 4. Sex differences: all chromosomes versus autosomes

`04_sex_metrics_autosomes.py` compares hotspot metrics between sexes on all chromosomes and on autosomes only
(Mann–Whitney U, Benjamini–Hochberg). Chromosome Y deletions assigned to females inflated the apparent sex
dimorphism. On autosomes only normalized entropy remains different (q = 0.027).

Output: `manuscript_tables/sex_comparison_all_vs_autosomes.tsv`.

## Other checks reported in the manuscript

- ISS classifier accuracy 0.353, below the majority-class baseline 0.357 (not informative).
- Cluster stability: ARI interquartile range 0.17–0.68; survival by cluster p = 0.33.
- Loss of Y not associated with age (p = 0.47).

## Reproduce

```bash
export COMMPASS_RESULTS=/path/to/run_20260123_154712/results
export COMMPASS_PROCESSED=/path/to/run_20260123_154712/processed
export COMMPASS_OUT=outputs/post_pipeline
python scripts/reanalysis/01_sex_adjusted_models.py
SEED=1 NB=50 python scripts/reanalysis/02_bootstrap_cindex_optimism.py   # repeat with SEED=2..4
AGG=1 python scripts/reanalysis/02_bootstrap_cindex_optimism.py
python scripts/reanalysis/03_artifact_sensitivity.py
python scripts/reanalysis/04_sex_metrics_autosomes.py
python scripts/figures/make_manuscript_figures.py
```
