"""Figure 1: overview of the pipeline, with the quality-control steps.

Inputs:  none (schematic; numbers are typed from the V18 run)
Outputs: Fig1_V20_proposta.png in the working directory
Usage:   python fig1_pipeline.py
"""
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
fig, ax = plt.subplots(figsize=(11, 8.6), dpi=300); ax.set_xlim(0, 110); ax.set_ylim(0, 92); ax.axis("off")
QC, AN, OUT = ("#EAF2F8", "#2E86C1"), ("#EAF7EE", "#229954"), ("#FDF2E9", "#CA6F1E")
def box(x, y, w, h, title, body, c):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.3,rounding_size=1.2", fc=c[0], ec=c[1], lw=1.2))
    ax.text(x + w / 2, y + h - 2.2, title, ha="center", va="top", fontsize=9.5, fontweight="bold")
    ax.text(x + w / 2, y + h - 6.0, body, ha="center", va="top", fontsize=7.8, linespacing=1.35)
def arrow(x1, y1, x2, y2):
    ax.annotate("", (x2, y2), (x1, y1), arrowprops=dict(arrowstyle="-|>", color="#566573", lw=1.1))
# coluna de controle de qualidade
box(30, 80, 50, 10, "GDC copy-number segment files", "MMRF CoMMpass WGS, GATK4 (panel of normals)\n1,010 files from 908 patients", QC)
box(30, 66, 50, 10, "One sample per patient", "earliest available sample (886 baseline);\n83 patients had 2–5 files", QC)
box(30, 52, 50, 10, "Copy-number classification", "primary scheme + Skerget et al. + CNVkit defaults;\n598,693 high-confidence segments", QC)
box(30, 38, 50, 10, "Three resolutions and breakpoints", "exact interval · cytoband · 1 Mb window;\nbreakpoints = segment edges", QC)
for y in (80, 66, 52): arrow(55, y, 55, y - 4)
# ramos
box(1, 16, 33, 18, "Recurrence and artifacts", "prevalence at three resolutions;\npericentromeric bands, segmental\nduplications, coordinates shared\nby ≥ 50 patients, germline CNV", AN)
box(38.5, 16, 33, 18, "Breakpoint burden", "BP_total, hotspot metrics;\nartifact filters (A–D);\nthree classification schemes;\nfunctional form and cutpoints", AN)
box(76, 16, 33, 18, "Gene-level events", "hyperdiploidy (IMWG);\n1q gain in unique sequence;\n13q14 loss; tumor suppressor\ngenes with LoF mutations", AN)
for x in (17.5, 55, 92.5): arrow(55, 38, x, 34.6)
box(20, 1, 70, 11, "Clinical association", "overall survival: Kaplan–Meier, Cox models M1–M6 (ISS, hyperdiploidy, age, sex, 1q gain),\nSchoenfeld residuals, RMST, Firth; ISS stage: chi-square", OUT)
for x in (17.5, 55, 92.5): arrow(x, 16, 55, 12.6)
fig.tight_layout(); fig.savefig("Fig1_V20_proposta.png"); print("ok")
