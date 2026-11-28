"""Figure 4: nested Cox models comparing breakpoint burden with ISS (N = 879). Same plot as fig3_fig4_km_forest.py,
without the overall title and with the symbol legend placed outside the error bars.

Inputs:  $COMMPASS_ROOT/V19_5_figuras/Fig4_forest_data.tsv (= manuscript_tables/v18/fig4_forest_data.tsv)
Outputs: Fig4_forest_V20.pdf, Fig4_forest_V20_HD.png and Fig4_forest_V20_HD.tif next to this script
Usage:   python fig4_forest.py
"""
import os
COMMPASS_ROOT = os.environ.get("COMMPASS_ROOT", ".")  # local copy of the project folder (see scripts/v18/README.md)
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D; from matplotlib.ticker import NullFormatter
OUT = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": "#333", "axes.linewidth": 1.0,
  "savefig.facecolor": "white", "figure.facecolor": "white", "axes.spines.top": False, "axes.spines.right": False})
COL = {"ISS": "#C62828", "BP": "#1565C0", "HRD": "#2E7D32", "age": "#6A1B9A", "sex": "#EF6C00", "g1q": "#00838F"}
LAB = {"ISS": ("ISS (per stage)", "ISS"), "BP_high": ("BP_total > 1128", "BP"), "log10_BP_std": ("log10(BP_total), per SD", "BP"),
       "HRD": ("Hyperdiploidy", "HRD"), "age_z": ("Age, per SD", "age"), "male": ("Male sex", "sex"), "g1q": ("1q gain", "g1q")}
pfmt = lambda p: "p < 0.001" if p < 0.001 else f"p = {p:.3f}"
fd = pd.read_csv(COMMPASS_ROOT + "/V19_5_figuras/Fig4_forest_data.tsv", sep="\t")
fig = plt.figure(figsize=(11, 8.6)); gs = fig.add_gridspec(1, 3, width_ratios=[2.6, 3, 2.1], wspace=0.02)
axl, ax, axr = fig.add_subplot(gs[0]), fig.add_subplot(gs[1]), fig.add_subplot(gs[2]); y = 0
for mname in fd.model.unique():
    sub_ = fd[fd.model == mname]; axl.text(0, y + 0.55, mname, fontweight="bold", fontsize=9, va="bottom")
    for _, r in sub_.iterrows():
        lab, k = LAB[r["var"]]; col = COL[k]; sig = r.p < 0.05
        ax.errorbar(r.HR, y, xerr=[[r.HR - r.lo], [r.hi - r.HR]], fmt="o" if sig else "s", color=col, ecolor=col, ms=7, mfc=col if sig else "white", capsize=3, lw=1.6)
        axl.text(0.04, y, lab, va="center", fontsize=9)
        axr.text(0.02, y, f"{r.HR:.2f} ({r.lo:.2f}–{r.hi:.2f})   {pfmt(r.p)}", va="center", fontsize=8.8, family="DejaVu Sans Mono"); y -= 1
    y -= 0.9
for a in (axl, axr): a.set_xlim(0, 1); a.axis("off")
for a in (axl, ax, axr): a.set_ylim(y + 0.6, 1.4)
ax.axvline(1, color="gray", ls="--", lw=1); ax.set_xscale("log"); ax.set_xlim(0.4, 3.5)
ax.set_xticks([0.5, 0.75, 1, 1.5, 2, 3]); ax.set_xticklabels(["0.5", "0.75", "1", "1.5", "2", "3"]); ax.xaxis.set_minor_formatter(NullFormatter())
ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_xlabel("Hazard ratio (95% CI), log scale"); ax.grid(axis="x", alpha=0.25)
axr.text(0.02, 1.0, "HR (95% CI)", fontweight="bold", fontsize=9, va="center")
ax.legend(handles=[Line2D([0], [0], marker="o", color="gray", ls="none", label="p < 0.05"), Line2D([0], [0], marker="s", color="gray", mfc="white", ls="none", label="p ≥ 0.05")], loc="upper left", fontsize=8, frameon=True)
fig.text(0.5, 0.02, "M5 = ISS + BP_total > 1128 + hyperdiploidy + age + sex; M6 = M5 + 1q gain.", ha="center", fontsize=8.5, color="#444")
for ext in ("pdf",): fig.savefig(os.path.join(OUT, "Fig4_forest_V20.pdf"), bbox_inches="tight")
fig.savefig(os.path.join(OUT, "Fig4_forest_V20_HD.png"), dpi=600, bbox_inches="tight")
fig.savefig(os.path.join(OUT, "Fig4_forest_V20_HD.tif"), dpi=600, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"}); print("ok")
