"""Supplementary Figure S8: functional form of BP_total. (A) Kaplan-Meier by BP_total quartile, truncated at 48
months; (B) cutpoint search (17 candidates, raw and Bonferroni p); (C) restricted cubic spline of log10(BP_total)
adjusted for hyperdiploidy, age and sex.

Inputs:  V18 results: prediction_dataset_top50_bins1Mb.tsv, hrd/hrd_classification.tsv,
         nonlinearity/bp_quartile_descriptive.tsv, nonlinearity/bp_total_cutpoint_search.tsv
Outputs: FigS8_V20.png in the working directory
Usage:   python figS8_functional_form.py
"""
import os
COMMPASS_ROOT = os.environ.get("COMMPASS_ROOT", ".")  # local copy of the project folder (see scripts/v18/README.md)
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.duration.survfunc import SurvfuncRight
from scipy.stats import chi2
R = COMMPASS_ROOT + "/V18_uma_amostra_por_paciente/05_resultados_pipeline/results"
d = pd.read_csv(R + "/prediction_dataset_top50_bins1Mb.tsv", sep="\t").dropna(subset=["BP_total"])
h = pd.read_csv(R + "/hrd/hrd_classification.tsv", sep="\t")[["Participant_ID", "HRD_status"]]
d = d.merge(h, on="Participant_ID")
d["Q"] = pd.qcut(d.BP_total.rank(method="first"), 4, labels=False)  # quartiles in the 908 patients, as in the pipeline
qd = pd.read_csv(R + "/nonlinearity/bp_quartile_descriptive.tsv", sep="	")
d = d[d.time > 0].copy()
d["HRD"] = (d.HRD_status == "HRD").astype(int); d["male"] = (d.sex == "male").astype(int)
d["age_z"] = (d.age - d.age.mean()) / d.age.std(); d["months"] = d.time / 30.4375
print("N", len(d), "events", d.event.sum())
fig, ax = plt.subplots(1, 3, figsize=(17, 5.2), dpi=300)
# (A) quartiles
q = d["Q"]
cols = ["#1F77B4", "#2CA02C", "#E5A100", "#D62728"]
for k in range(4):
    x = d[q == k]; sf = SurvfuncRight(x.months, x.event)
    t = np.r_[0, sf.surv_times]; s = np.r_[1, sf.surv_prob]; keep = t <= 48
    ax[0].step(np.r_[t[keep], 48], np.r_[s[keep], s[keep][-1]], where="post", color=cols[k], lw=1.8,
               label=f"Q{k+1} ({int(qd.bp_min[k])}–{int(qd.bp_max[k])}): n = {int(qd.n[k])}, deaths = {int(qd.events[k])} ({qd.event_rate[k]:.1f}%)")
ax[0].set_xlim(0, 48); ax[0].set_ylim(0, 1.02); ax[0].set_xticks([0, 12, 24, 36, 48])
ax[0].set_xlabel("Months"); ax[0].set_ylabel("Overall survival probability")
ax[0].legend(loc="lower left", fontsize=7.5, frameon=False)
ax[0].text(47, 0.97, "Ordinal Cox (HRD, age, sex):\nHR 1.09 per quartile (0.96–1.25); p = 0.20", ha="right", va="top", fontsize=7.5)
ax[0].set_title("A) Survival by BP_total quartile", loc="left", fontweight="bold", fontsize=11)
# (B) cutpoint search
c = pd.read_csv(R + "/nonlinearity/bp_total_cutpoint_search.tsv", sep="\t")
ax[1].plot(c.cutpoint, -np.log10(c.p_raw), "o-", color="#1F77B4", label="Raw p")
ax[1].plot(c.cutpoint, -np.log10(c.p_bonferroni), "s-", color="#D62728", label="Bonferroni-corrected p (17 tests)")
ax[1].axhline(-np.log10(0.05), ls="--", color="grey", lw=1, label="p = 0.05")
for v, lab in ((1127.1, "1128 (used)"), (1219.6, "1220 (lowest p)")):
    r = c.loc[(c.cutpoint - v).abs().idxmin()]
    ax[1].annotate(lab, (r.cutpoint, -np.log10(r.p_raw)), xytext=(8, 8), textcoords="offset points", fontsize=7.5)
ax[1].set_xlabel("BP_total cutpoint (10th to 90th percentile)"); ax[1].set_ylabel("−log10(p), log-rank")
ax[1].legend(fontsize=7.5, frameon=False, loc="upper left")
ax[1].set_title("B) Cutpoint search", loc="left", fontweight="bold", fontsize=11)
# (C) restricted cubic spline (Harrell), 3 knots at the 10th, 50th and 90th percentiles of log10(BP_total)
lx = np.log10(d.BP_total.values); kn = np.percentile(lx, [10, 50, 90])
def rcs(x, k):
    t1, t2, t3 = k; p = lambda u: np.maximum(u, 0) ** 3
    return (p(x - t1) - p(x - t2) * (t3 - t1) / (t3 - t2) + p(x - t3) * (t2 - t1) / (t3 - t2)) / (t3 - t1) ** 2
cov = d[["HRD", "age_z", "male"]].values
Xl = np.column_stack([lx, cov]); Xs = np.column_stack([lx, rcs(lx, kn), cov])
ml = PHReg(d.time, Xl, status=d.event, ties="breslow").fit(); ms = PHReg(d.time, Xs, status=d.event, ties="breslow").fit()
lrt = 2 * (ms.llf - ml.llf); p = chi2.sf(lrt, 1); print("LRT spline vs linear", round(lrt, 3), round(p, 4))
grid = np.linspace(np.percentile(lx, 1), np.percentile(lx, 99), 200); ref = np.median(lx)
fs = ms.params[0] * (grid - ref) + ms.params[1] * (rcs(grid, kn) - rcs(np.array([ref]), kn))
fl = ml.params[0] * (grid - ref)
ax[2].plot(10 ** grid, fs, color="#1F77B4", lw=2, label=f"Restricted cubic spline (3 knots); LRT p = {p:.2f}")
ax[2].plot(10 ** grid, fl, "--", color="#2CA02C", lw=1.5, label="Linear in log10(BP_total)")
for kk in kn: ax[2].axvline(10 ** kk, color="#BBBBBB", ls=":", lw=1)
ax[2].axvline(1128, color="#D62728", ls="--", lw=1, label="Cutpoint 1128")
ax[2].axhline(0, color="grey", lw=0.8); ax[2].set_xscale("log")
ax[2].set_xlabel("BP_total (log scale); dotted lines = knots"); ax[2].set_ylabel("log HR relative to the median (914)")
ax[2].legend(fontsize=7.5, frameon=False, loc="upper left")
ax[2].set_title("C) Functional form (adjusted for HRD, age and sex)", loc="left", fontweight="bold", fontsize=11)
for a in ax:
    for s in ("top", "right"): a.spines[s].set_visible(False)
fig.tight_layout(); fig.savefig("FigS8_V20.png"); print("ok")
