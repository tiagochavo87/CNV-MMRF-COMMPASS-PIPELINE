"""Supplementary Figure S2: Pearson correlation between age at diagnosis and CNV burden (total and per chromosome),
N = 908.

Inputs:  V18 results/pearson_corr_cnv_burden_vs_clinical.tsv (notebook output)
Outputs: FigS2_correlacao_idade.png and .pdf in the working directory
Usage:   python figS2_age_correlation.py
"""
import os
COMMPASS_ROOT = os.environ.get("COMMPASS_ROOT", ".")  # local copy of the project folder (see scripts/v18/README.md)
import pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = COMMPASS_ROOT + "/V18_uma_amostra_por_paciente/05_resultados_pipeline/results"
c = pd.read_csv(R + "/pearson_corr_cnv_burden_vs_clinical.tsv", sep="\t", index_col=0)
rows = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "Total_CNVs"]
r = c.loc[rows, "age"]
lab = [x.replace("chr", "Chr ") if x != "Total_CNVs" else "Total burden" for x in rows]
fig, ax = plt.subplots(figsize=(6.7, 7.2), dpi=300)
y = list(range(len(rows)))[::-1]
ax.axvline(0, color="#9AA0A6", lw=1)
for v in (-0.1, 0.1): ax.axvline(v, color="#E3E5E8", lw=0.8, zorder=0)
ax.hlines(y, 0, r.values, color="#2E5496", lw=2)
ax.scatter(r.values, y, s=40, color="#2E5496", zorder=3)
ax.scatter([r["Total_CNVs"]], [y[-1]], s=70, color="#2E5496", edgecolor="black", lw=0.8, zorder=4)
ax.set_yticks(y); ax.set_yticklabels(lab, fontsize=8)
ax.set_xlim(-0.15, 0.15); ax.set_xlabel("Pearson r with age at diagnosis", fontsize=9)
ax.tick_params(axis="x", labelsize=8)
for s in ("top", "right"): ax.spines[s].set_visible(False)
ax.text(r["Total_CNVs"] + 0.008, y[-1], f"r = {r['Total_CNVs']:.3f}", va="center", fontsize=8)
fig.tight_layout(); fig.savefig("FigS2_correlacao_idade.png"); fig.savefig("FigS2_correlacao_idade.pdf")
print(r.round(3).to_string()); print("range", r.drop('Total_CNVs').min().round(3), r.drop('Total_CNVs').max().round(3))
print("time,event total:", round(c.loc["Total_CNVs","time"],3), round(c.loc["Total_CNVs","event"],3))
