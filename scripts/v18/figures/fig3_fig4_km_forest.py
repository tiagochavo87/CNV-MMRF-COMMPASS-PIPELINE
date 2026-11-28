"""Figure 3 (Kaplan-Meier by ISS and by BP_total > 1128) and the nested Cox models M1-M6 of Figure 4.

Inputs:  model_data_907b.tsv in the working directory (from tables/tableS9_ph_rmst.py; patient-level, not distributed)
Outputs: in $COMMPASS_ROOT/V19_5_figuras: Fig3_KM_ISS_BP.png/.pdf, Fig4_forest_models.png/.pdf and
         Fig4_forest_data.tsv (= manuscript_tables/v18/fig4_forest_data.tsv), the input of fig4_forest.py
Usage:   python fig3_fig4_km_forest.py
"""
import os
COMMPASS_ROOT = os.environ.get("COMMPASS_ROOT", ".")  # local copy of the project folder (see scripts/v18/README.md)
import os, warnings, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D; from matplotlib.ticker import NullFormatter
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.plotting import add_at_risk_counts
from lifelines.statistics import multivariate_logrank_test, logrank_test
warnings.filterwarnings("ignore")
OUT = COMMPASS_ROOT + "/V19_5_figuras"; DPI = 600
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": "#333", "axes.linewidth": 1.0,
  "savefig.facecolor": "white", "figure.facecolor": "white", "axes.spines.top": False, "axes.spines.right": False})
COL = {"ISS": "#C62828", "BP": "#1565C0", "HRD": "#2E7D32", "age": "#6A1B9A", "sex": "#EF6C00", "g1q": "#00838F"}
def save(fig, name):
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=DPI, bbox_inches="tight"); fig.savefig(os.path.join(OUT, name + ".pdf"), bbox_inches="tight"); plt.close(fig); print("[ok]", name)
def pfmt(p): return "p < 0.001" if p < 0.001 else f"p = {p:.3f}"
d = pd.read_csv("model_data_907b.tsv", sep="\t")
d["time"] = d.t * 365.25; d["ISS"] = d.iss; d["HRD"] = d.hrd; d["BP_high"] = d.bp_high; d["log10_BP_std"] = d.log10bp_sd; d["g1q"] = d.gain1q
e = d.dropna(subset=["ISS"]).copy(); e["age_z"] = (e.age - e.age.mean()) / e.age.std()
LAB = {"ISS": ("ISS (per stage)", "ISS"), "BP_high": ("BP_total > 1128", "BP"), "log10_BP_std": ("log10(BP_total), per SD", "BP"),
       "HRD": ("Hyperdiploidy", "HRD"), "age_z": ("Age, per SD", "age"), "male": ("Male sex", "sex"), "g1q": ("1q gain", "g1q")}
models = [("M1: ISS", ["ISS"]), ("M2: BP_total > 1128", ["BP_high"]), ("M3: log10(BP_total)", ["log10_BP_std"]),
          ("M4: ISS + BP_total > 1128", ["ISS", "BP_high"]), ("M5: full model", ["ISS", "BP_high", "HRD", "age_z", "male"]),
          ("M6: full model + 1q gain", ["ISS", "BP_high", "HRD", "age_z", "male", "g1q"])]
rows = []
for mname, cols in models:
    c = CoxPHFitter().fit(e[["time", "event"] + cols], "time", "event")
    for v in cols:
        s = c.summary.loc[v]; rows.append((mname, v, s["exp(coef)"], s["exp(coef) lower 95%"], s["exp(coef) upper 95%"], s["p"]))
fd = pd.DataFrame(rows, columns=["model", "var", "HR", "lo", "hi", "p"]); fd.to_csv(os.path.join(OUT, "Fig4_forest_data.tsv"), sep="\t", index=False)
fig = plt.figure(figsize=(11, 9)); gs = fig.add_gridspec(1, 3, width_ratios=[2.6, 3, 2.1], wspace=0.02)
axl, ax, axr = fig.add_subplot(gs[0]), fig.add_subplot(gs[1]), fig.add_subplot(gs[2]); y = 0
for mname, cols in models:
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
ax.legend(handles=[Line2D([0], [0], marker="o", color="gray", ls="none", label="p < 0.05"), Line2D([0], [0], marker="s", color="gray", mfc="white", ls="none", label="p ≥ 0.05")], loc="lower right", fontsize=8, frameon=True)
fig.suptitle(f"Cox models: breakpoint burden and ISS (N = {len(e)}, events = {int(e.event.sum())})", fontweight="bold", y=0.95)
fig.text(0.5, 0.02, "M5 = ISS + BP_total > 1128 + hyperdiploidy + age + sex; M6 = M5 + 1q gain.", ha="center", fontsize=8.5, color="#444")
save(fig, "Fig4_forest_models")
# Fig 3
XMAX = 48; TK = [0, 12, 24, 36, 48]
fig, (a1, a2) = plt.subplots(1, 2, figsize=(12.5, 5.6)); kms = []
for st, col in [(1, "#2E7D32"), (2, "#F57C00"), (3, "#C62828")]:
    s = e[e.ISS == st]; k = KaplanMeierFitter(label=f"ISS {['I','II','III'][st-1]}").fit(s.time / 30.44, s.event); k.plot_survival_function(ax=a1, color=col, ci_alpha=0.12); kms.append(k)
pA = multivariate_logrank_test(e.time, e.ISS, e.event).p_value
a1.set_xlim(0, XMAX); a1.set_xticks(TK); add_at_risk_counts(*kms, ax=a1, rows_to_show=["At risk"], fontsize=8, xticks=TK)
a1.set_title(f"A) ISS stage (N = {len(e)}; log-rank {pfmt(pA)})", fontweight="bold", fontsize=10.5); kms = []
for g, col, lab in [(0, "#1565C0", "BP_total ≤ 1128"), (1, "#D32F2F", "BP_total > 1128")]:
    s = d[d.BP_high == g]; k = KaplanMeierFitter(label=lab).fit(s.time / 30.44, s.event); k.plot_survival_function(ax=a2, color=col, ci_alpha=0.12); kms.append(k)
pB = logrank_test(d.time[d.BP_high == 1], d.time[d.BP_high == 0], d.event[d.BP_high == 1], d.event[d.BP_high == 0]).p_value
a2.set_xlim(0, XMAX); a2.set_xticks(TK); add_at_risk_counts(*kms, ax=a2, rows_to_show=["At risk"], fontsize=8, xticks=TK)
a2.set_title(f"B) Breakpoint burden (N = {len(d)}; log-rank {pfmt(pB)})", fontweight="bold", fontsize=10.5)
for a in (a1, a2): a.set_ylim(0, 1.02); a.set_xlim(0, XMAX); a.set_xlabel("Months"); a.set_ylabel("Overall survival probability"); a.grid(alpha=0.25); a.legend(loc="lower left", fontsize=9, frameon=False)
plt.tight_layout(); save(fig, "Fig3_KM_ISS_BP")
print(fd.round(3).to_string())
