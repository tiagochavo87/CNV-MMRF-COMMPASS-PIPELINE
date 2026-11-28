#!/bin/bash
# Runs the complementary analyses (clusters, 2q13 x ISS, karyotype) and the tumor suppressor gene scripts on a
# notebook run. Manuscript items: Supplementary Figure S4, cluster results, Supplementary Table S10, Figures S10-S11.
# Expects the original scripts under $COMMPASS_ROOT/02_codigo (analises_complementares/, tsg/scripts/) and the
# external inputs under $COMMPASS_ROOT/03_dados_processados/entradas_externas/.
# Outputs: <output_dir>/{clusters,tsg} with logs log_complementares.txt and log_tsg.txt.
# Usage: run_complementary.sh <run_dir (outputs/run_X)> <output_dir>
RUN=$(realpath $1); OUT=$2; U=${COMMPASS_ROOT:-.}
mkdir -p $OUT/clusters $OUT/tsg $OUT/chr14; OUT=$(realpath $OUT)
# --- complementary analyses (RES_DIR = the script folder)
cd $OUT/clusters
cp $U/02_codigo/analises_complementares/analise_*.py .
ln -sf $RUN/results/prediction_dataset_top50_bins1Mb.tsv .
ln -sf $RUN/processed/combined_cnvs_filtrado_somatica.txt .
ln -sf $RUN/processed/cytoBand_hg38.tsv .
ln -sf $RUN/results/hrd/hrd_classification.tsv .
for s in analise_clusters.py analise_clusters_por_regiao.py analise_assinatura_genomewide.py analise_2q13_iss.py analise_bp_por_cariotipo3.py; do echo "### $s"; MPLBACKEND=Agg python3 $s 2>&1 | tail -40; done > log_complementares.txt 2>&1
# --- TSG
cd $OUT/tsg
for s in tsg_inactivation_analysis.py tsg_km3_sem_filtro.py tsg_lof_vs_cnvs.py tsg_tabela_completa.py top_regioes_biologicas_tsg.py; do
  sed -e "s#^RESULTS_DIR *=.*#RESULTS_DIR = r\"$OUT/tsg\"#" -e "s#^CNV_SEGMENTS_FILE *=.*#CNV_SEGMENTS_FILE = r\"$RUN/processed/combined_cnvs_filtrado_somatica.txt\"#" -e "s#^CYTOBAND_FILE *=.*#CYTOBAND_FILE = r\"$RUN/processed/cytoBand_hg38.tsv\"#" $U/02_codigo/tsg/scripts/$s > $s
done
ln -sf $U/03_dados_processados/entradas_externas/Cosmic_CancerGeneCensus_v104_GRCh38.tsv.gz .
ln -sf $U/03_dados_processados/entradas_externas/MMRF-Commpass_somaticmutations_all.xlsx .
ln -sf $RUN/results/os_df_patient_level.tsv .
ln -sf $RUN/results/cnv_recurrence_by_cytoband.tsv .
ln -sf $RUN/results/cnv_recurrence_by_bins_1Mb.tsv .
ln -sf $RUN/results/cnv_recurrence_by_segmentid_exact__by_patient.tsv .
for s in tsg_inactivation_analysis.py tsg_km3_sem_filtro.py tsg_lof_vs_cnvs.py tsg_tabela_completa.py top_regioes_biologicas_tsg.py; do echo "### $s"; MPLBACKEND=Agg python3 $s 2>&1 | tail -60; done > log_tsg.txt 2>&1
echo DONE > $OUT/DONE
