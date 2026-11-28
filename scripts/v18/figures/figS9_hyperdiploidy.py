"""Supplementary Figure S9: hyperdiploidy.
Panel A: trisomy frequency per odd chromosome in this cohort (N = 908).
Panel B: hazard ratio for hyperdiploidy in four models (values from the sex-adjusted Cox models and the Figure 4
data, typed in the script).

Inputs:  V18 results/hrd/hrd_classification.tsv
Outputs: FigS9_V20.png next to this script
Usage:   python figS9_hyperdiploidy.py
"""
import os
COMMPASS_ROOT = os.environ.get("COMMPASS_ROOT", ".")  # local copy of the project folder (see scripts/v18/README.md)
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

B = Path(COMMPASS_ROOT)
HRD = B / "V18_uma_amostra_por_paciente/05_resultados_pipeline/results/hrd/hrd_classification.tsv"
OUT = Path(__file__).with_name("FigS9_V20.png")

d = pd.read_csv(HRD, sep="\t")
N = len(d)
chrs = [3, 5, 7, 9, 11, 15, 19, 21]
n = [int(d[f"chr{c}_trisomy"].sum()) for c in chrs]
pct = [100 * k / N for k in n]

hr = [("HRD alone", 0.74, 0.55, 0.99, "0.044"),
      ("+ log10(BP_total)", 0.75, 0.56, 1.01, "0.054"),
      ("+ log10(BP_total) + age + sex", 0.71, 0.53, 0.95, "0.021"),
      ("+ ISS + BP_total>1128 + age + sex", 0.65, 0.48, 0.88, "0.006")]

plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
fig, (a, b) = plt.subplots(1, 2, figsize=(16, 6), gridspec_kw={"width_ratios": [1, 1.25]})

bars = a.bar([str(c) for c in chrs], pct, color="#2373b5", width=0.6)
for r, k, p in zip(bars, n, pct):
    a.text(r.get_x() + r.get_width() / 2, p + 0.8, f"{p:.1f}%\n(n = {k})", ha="center", va="bottom", fontsize=9)
a.set_ylim(0, 60); a.set_ylabel("Trisomy frequency (%)"); a.set_xlabel("Chromosome")
a.set_title(f"A) Trisomy frequencies (N = {N})", fontweight="bold")
a.grid(axis="y", alpha=0.3)

ys = list(range(len(hr)))[::-1]
for y, (lab, h, lo, hi, p) in zip(ys, hr):
    b.errorbar(h, y, xerr=[[h - lo], [hi - h]], fmt="o", color="#2e7d32", ms=9, capsize=4, lw=2)
    b.text(1.62, y, f"{h:.2f} ({lo:.2f}–{hi:.2f})   p = {p}", va="center", family="monospace", fontsize=10)
b.axvline(1, ls="--", color="grey")
b.set_yticks(ys); b.set_yticklabels([x[0] for x in hr])
b.set_xlim(0.4, 1.6); b.set_xlabel("HR for hyperdiploidy (95% CI)")
b.set_title("B) Hyperdiploidy and overall survival", fontweight="bold")
b.grid(axis="x", alpha=0.3)

fig.tight_layout()
fig.savefig(OUT, dpi=300, bbox_inches="tight")
print(OUT, list(zip(chrs, n, [round(x, 1) for x in pct])))
