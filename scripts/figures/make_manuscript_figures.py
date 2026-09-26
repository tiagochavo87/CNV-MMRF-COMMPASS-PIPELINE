"""Manuscript figures (main Figures 3–5 and Supplementary Figures S6, S8–S13).

Reads the V17 notebook outputs (config.RES / config.PROC) and the post-pipeline outputs of
scripts/reanalysis (run 01–04 first). Writes PNG (600 dpi) and PDF to outputs/post_pipeline/figures/.
    Fig_KM_ISS_BP            -> Figure 3
    Fig_forest_models_ISS    -> Figure 4
    Fig_cindex_comparison    -> Figure 5
    FigS_KM_clusters         -> Supplementary Figure S6
    FigS_sensitivity_summary -> Supplementary Figure S9
    FigS_sensitivity_forest  -> Supplementary Figure S10
    FigS_artifact_filters    -> Supplementary Figure S11
    FigS_hrd_summary         -> Supplementary Figure S12
    FigS_sex_hotspots_autosomes -> Supplementary Figure S13
"""
import os, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from lifelines import CoxPHFitter
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config import RES, PROC, OUT as POST, out_dir, load_clinical, iss_subset
warnings.filterwarnings("ignore")
V17 = str(RES)
OUT = str(out_dir("figures"))
DPI = 600
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": "#333", "axes.linewidth": 1.0,
                     "savefig.facecolor": "white", "figure.facecolor": "white", "axes.spines.top": False, "axes.spines.right": False})
COL = {"ISS": "#C62828", "BP": "#1565C0", "HRD": "#2E7D32", "age": "#6A1B9A", "sex": "#EF6C00"}
SCHEME = {"Chaves_2026": ("Primary (this study)", "#2E86AB"), "Skerget_2024": ("Skerget et al. 2024", "#A23B72"),
          "Talevich_2016": ("CNVkit defaults", "#F18F01")}
def save(fig, name):
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=DPI, bbox_inches="tight")
    fig.savefig(os.path.join(OUT, name + ".pdf"), bbox_inches="tight"); plt.close(fig); print("[ok]", name)
def pfmt(p): return "p < 0.001" if p < 0.001 else f"p = {p:.3f}"

# ---------- clinical data (same sources as V17)
d = load_clinical(); e = iss_subset(d)
def fit(df, cols): return CoxPHFitter().fit(df[["time", "event"] + cols], "time", "event")
LAB = {"ISS": ("ISS (per stage)", "ISS"), "BP_high": ("BP_total > 1128", "BP"), "log10_BP_std": ("log10(BP_total), per SD", "BP"),
       "HRD": ("Hyperdiploidy", "HRD"), "age_z": ("Age, per SD", "age"), "male": ("Male sex", "sex")}

# ========== Fig. forest M1–M5 (com sexo)
models = [("M1: ISS", ["ISS"]), ("M2: BP_total > 1128", ["BP_high"]), ("M3: log10(BP_total)", ["log10_BP_std"]),
          ("M4: ISS + BP_total>1128", ["ISS", "BP_high"]), ("M5: full model", ["ISS", "BP_high", "HRD", "age_z", "male"])]
rows = []
for mname, cols in models:
    c = fit(e, cols)
    for v in cols:
        s = c.summary.loc[v]; rows.append((mname, v, s["exp(coef)"], s["exp(coef) lower 95%"], s["exp(coef) upper 95%"], s["p"], c.concordance_index_))
fd = pd.DataFrame(rows, columns=["model", "var", "HR", "lo", "hi", "p", "C"]); fd.to_csv(os.path.join(OUT, "forest_models_data.tsv"), sep="\t", index=False)
fig = plt.figure(figsize=(11, 7.6)); gs = fig.add_gridspec(1, 3, width_ratios=[2.8, 3, 2.1], wspace=0.02)
axl, ax, axr = fig.add_subplot(gs[0]), fig.add_subplot(gs[1]), fig.add_subplot(gs[2])
y = 0; yt = []; ylab = []; rt = []
for mname, cols in models:
    sub_ = fd[fd.model == mname]; C = sub_.C.iloc[0]
    axl.text(0, y + 0.55, f"{mname}   (C = {C:.3f})", fontweight="bold", fontsize=9, va="bottom")
    for _, r in sub_.iterrows():
        lab, k = LAB[r["var"]]; col = COL[k]; sig = r.p < 0.05
        ax.errorbar(r.HR, y, xerr=[[r.HR - r.lo], [r.hi - r.HR]], fmt="o" if sig else "s", color=col, ecolor=col,
                    ms=7, mfc=col if sig else "white", capsize=3, lw=1.6)
        axl.text(0.04, y, lab, va="center", fontsize=9)
        axr.text(0.02, y, f"{r.HR:.2f} ({r.lo:.2f}–{r.hi:.2f})   {pfmt(r.p)}", va="center", fontsize=8.8, family="DejaVu Sans Mono")
        y -= 1
    y -= 0.9
for a in (axl, axr):
    a.set_xlim(0, 1); a.axis("off")
for a in (axl, ax, axr): a.set_ylim(y + 0.6, 1.4)
ax.axvline(1, color="gray", ls="--", lw=1); ax.set_xscale("log"); ax.set_xlim(0.4, 3.5)
from matplotlib.ticker import NullFormatter
ax.set_xticks([0.5, 0.75, 1, 1.5, 2, 3]); ax.set_xticklabels(["0.5", "0.75", "1", "1.5", "2", "3"]); ax.xaxis.set_minor_formatter(NullFormatter())
ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_xlabel("Hazard ratio (95% CI), log scale"); ax.grid(axis="x", alpha=0.25)
axr.text(0.02, 1.0, "HR (95% CI)", fontweight="bold", fontsize=9, va="center")
ax.legend(handles=[Line2D([0], [0], marker="o", color="gray", ls="none", label="p < 0.05"),
                   Line2D([0], [0], marker="s", color="gray", mfc="white", ls="none", label="p ≥ 0.05")], loc="lower right", fontsize=8, frameon=True)
fig.suptitle(f"Cox models: breakpoint burden and ISS (N = {len(e)}, events = {int(e.event.sum())})", fontweight="bold", y=0.96)
fig.text(0.5, 0.015, "M5 (full model) = ISS + BP_total > 1128 + hyperdiploidy + age + sex. C = apparent Harrell C-index.", ha="center", fontsize=8.5, color="#444")
save(fig, "Fig_forest_models_ISS")

# ========== Fig. C-index aparente × corrigido
bt = pd.read_csv(POST / "bootstrap_cindex" / "cindex_optimism.tsv", sep="\t").set_index("model")
order = [("M1_ISS", "ISS"), ("M4_ISS_BPhigh", "ISS +\nBP_total>1128"), ("ref_ISS_age_sex", "ISS +\nage + sex"),
         ("ref_ISS_HRD_age_sex", "ISS + HRD +\nage + sex"), ("M5_ISS_BPhigh_HRD_age_sex", "ISS + HRD + age + sex\n+ BP_total>1128")]
fig, ax = plt.subplots(figsize=(9, 5.2)); x = np.arange(len(order)); w = 0.36
app = [bt.loc[k, "C_apparent"] for k, _ in order]; cor = [bt.loc[k, "C_corrected"] for k, _ in order]
cols = ["#9E9E9E", "#1565C0", "#9E9E9E", "#9E9E9E", "#1565C0"]
b1 = ax.bar(x - w / 2, app, w, color="white", edgecolor=cols, lw=1.5, hatch="///", label="Apparent")
b2 = ax.bar(x + w / 2, cor, w, color=cols, edgecolor="black", lw=0.6, label="Optimism-corrected (bootstrap, B = 200)")
for xi, a_, c_ in zip(x, app, cor):
    ax.text(xi - w / 2, a_ + 0.002, f"{a_:.3f}", ha="center", fontsize=8.5); ax.text(xi + w / 2, c_ + 0.002, f"{c_:.3f}", ha="center", fontsize=8.5, fontweight="bold")
ax.set_xticks(x); ax.set_xticklabels([l for _, l in order], fontsize=9); ax.set_ylim(0.65, 0.74); ax.set_ylabel("Harrell's C-index")
ax.grid(axis="y", alpha=0.25); ax.legend(loc="upper left", fontsize=8.5, frameon=False)
ax.set_title("Model discrimination (N = 880; blue = models with breakpoint burden)", fontweight="bold", fontsize=11)
ax.set_ylim(0.65, 0.735)
fig.text(0.5, -0.04, "Adding BP_total > 1128 to ISS + HRD + age + sex: optimism-corrected ΔC = +0.010 (95% CI 0.001–0.024)", ha="center", fontsize=9, color="#1565C0")
save(fig, "Fig_cindex_comparison")

# ========== Figuras que dependem dos segmentos
HC = ["Loss (1 copy)", "Homozygous deletion (0 copies)", "Gain (3 copies)", "High-level amplification (≥4 copies)"]
seg = pd.read_csv(PROC / "combined_cnvs_classified_adjusted.tsv", sep="\t",
                  usecols=["Chromosome", "Start", "End", "Segment_Mean", "Participant_ID", "CNV_Type_Ajustado"], dtype={"Chromosome": str})
# ---- sensibilidade: log10 BP por esquema, 3 modelos
SC = {"Chaves_2026": (-1.5, -0.5, -0.2, 0.2, 0.5, 1.0), "Skerget_2024": (-2.32, -0.1613, -0.1613, 0.1613, 0.1613, 2.32),
      "Talevich_2016": (-1.1, -0.25, -0.25, 0.2, 0.2, 0.7)}
xv = seg.Segment_Mean.values; srows = []
for name, (hd, l1, n0, n1, g1, amp) in SC.items():
    neutral = (xv >= n0) & (xv <= n1); hcm = ((xv <= hd) | (xv < l1) | (xv >= amp) | (xv > g1)) & ~neutral & ~np.isnan(xv)
    bp = seg[hcm].groupby("Participant_ID").size().mul(2).rename("BPs")
    z = d.merge(bp, left_on="Participant_ID", right_index=True, how="left"); z["l"] = np.log10(z.BPs.clip(lower=1)); z["l"] = (z.l - z.l.mean()) / z.l.std()
    for mlab, cov in [("Univariate", []), ("+ HRD", ["HRD"]), ("+ HRD + age + sex", ["HRD", "age_z", "male"])]:
        s = fit(z, ["l"] + cov).summary.loc["l"]; srows.append((name, mlab, s["exp(coef)"], s["exp(coef) lower 95%"], s["exp(coef) upper 95%"], s["p"]))
sd = pd.DataFrame(srows, columns=["scheme", "model", "HR", "lo", "hi", "p"]); sd.to_csv(os.path.join(OUT, "sensitivity_forest_data.tsv"), sep="\t", index=False)
fig, ax = plt.subplots(figsize=(8.5, 4.6)); off = {"Univariate": 0.25, "+ HRD": 0, "+ HRD + age + sex": -0.25}; mk = {"Univariate": "o", "+ HRD": "s", "+ HRD + age + sex": "^"}
for i, (k, (lab, col)) in enumerate(SCHEME.items()):
    for _, r in sd[sd.scheme == k].iterrows():
        yy = -i + off[r.model]; sig = r.p < 0.05
        ax.errorbar(r.HR, yy, xerr=[[r.HR - r.lo], [r.hi - r.HR]], fmt=mk[r.model], color=col, ecolor=col, ms=7, mfc=col if sig else "white", capsize=3, lw=1.5)
        ax.text(1.42, yy, f"{r.HR:.2f} ({r.lo:.2f}–{r.hi:.2f})  {pfmt(r.p)}", va="center", fontsize=8, family="DejaVu Sans Mono")
ax.axvline(1, color="gray", ls="--", lw=1); ax.set_xlim(0.9, 1.75); ax.set_yticks([0, -1, -2]); ax.set_yticklabels([v[0] for v in SCHEME.values()])
ax.set_xlabel("HR per SD of log10(BP_total) (95% CI)"); ax.grid(axis="x", alpha=0.25)
ax.legend(handles=[Line2D([0], [0], marker=mk[m], color="gray", ls="none", label=m) for m in mk], loc="upper center", fontsize=8.5, title="Adjustment", title_fontsize=8.5, frameon=False, bbox_to_anchor=(0.45, -0.16), ncol=3)
ax.set_title("Breakpoint burden under three copy-number classification schemes (N = 908)", fontweight="bold", fontsize=10.5)
save(fig, "FigS_sensitivity_forest")

# ---- métricas de hotspot por sexo: todos os cromossomos × autossomos
def hot(df):
    bp = pd.concat([df[["Participant_ID", "Chromosome", "Start"]].rename(columns={"Start": "pos"}), df[["Participant_ID", "Chromosome", "End"]].rename(columns={"End": "pos"})])
    bp["b"] = (bp.pos // 1_000_000) * 1_000_000; wc = bp.groupby(["Participant_ID", "Chromosome", "b"]).size().rename("n").reset_index()
    p95 = np.percentile(wc.n, 95); g = wc.groupby("Participant_ID").n
    def ent(v):
        v = np.asarray(v, float); v = v[v > 0]
        if len(v) <= 1: return 0.0
        p = v / v.sum(); return float(-(p * np.log(p)).sum() / np.log(len(p)))
    return pd.DataFrame({"HotspotCount_P95": g.apply(lambda s: (s >= p95).sum()), "HotspotScore_topK": g.apply(lambda s: np.sort(s.values)[::-1][:50].sum()), "HotspotEntropy": g.apply(ent)})
hc = seg[seg.CNV_Type_Ajustado.isin(HC)]
sexmap = d.set_index("Participant_ID").sex
Hall = hot(hc); Haut = hot(hc[~hc.Chromosome.isin(["X", "Y"])])
from scipy.stats import mannwhitneyu
fig, axes = plt.subplots(2, 3, figsize=(10.5, 6.6))
for j, m in enumerate(["HotspotScore_topK", "HotspotCount_P95", "HotspotEntropy"]):
    for i, (H, lab) in enumerate([(Hall, "All chromosomes"), (Haut, "Autosomes only")]):
        ax = axes[i, j]; a = H[m][H.index.map(sexmap) == "female"]; b = H[m][H.index.map(sexmap) == "male"]
        bpx = ax.boxplot([a, b], widths=0.55, showfliers=False, patch_artist=True, medianprops=dict(color="black"))
        for patch, c in zip(bpx["boxes"], ["#E57373", "#64B5F6"]): patch.set_facecolor(c); patch.set_alpha(0.8)
        ax.set_xticks([1, 2]); ax.set_xticklabels([f"Female\n(n={len(a)})", f"Male\n(n={len(b)})"], fontsize=8.5)
        p = mannwhitneyu(a, b).pvalue; ax.set_title(f"{m}\n{lab}: {pfmt(p)}", fontsize=9)
        ax.grid(axis="y", alpha=0.25)
fig.suptitle("Hotspot metrics by sex: differences depend on the sex chromosomes (raw Mann–Whitney p)", fontweight="bold", fontsize=10.5)
plt.tight_layout(); save(fig, "FigS_sex_hotspots_autosomes")

# ---- filtros de artefato
fa = pd.read_csv(POST / "artifact_sensitivity" / "bp_total_artifact_filters.tsv", sep="\t")
labs = {"none": "All breakpoints", "A_no_8p23.1_segdup": "(A) without 8p23.1 segmental-duplication blocks", "B_no_shared_50plus": "(B) without breakpoints shared by ≥50 patients",
        "C_no_homdel_lt10kb": "(C) without homozygous deletions <10 kb", "D_no_XY": "(D) without X and Y", "E_B+C+D": "(B) + (C) + (D) combined"}
fig, ax = plt.subplots(figsize=(9, 4.2))
for i, r in fa.iterrows():
    lo, hi = r.CI95_low, r.CI95_high; yy = -i; col = "#1565C0" if r.p < 0.05 else "#90A4AE"
    ax.errorbar(r.HR, yy, xerr=[[r.HR - lo], [hi - r.HR]], fmt="o", color=col, capsize=3, lw=1.6, ms=7)
    ax.text(1.36, yy, f"{r.HR:.2f} ({lo:.2f}–{hi:.2f})  {pfmt(r.p)}   removed {r.breakpoints_removed_pct:.0f}%", va="center", fontsize=8, family="DejaVu Sans Mono")
ax.set_yticks(-np.arange(len(fa))); ax.set_yticklabels([labs[v] for v in fa["filter"]], fontsize=8.5); ax.axvline(1, color="gray", ls="--", lw=1)
ax.set_xlim(0.95, 1.6); ax.set_xlabel("HR per SD of log10(BP_total), adjusted for HRD, age and sex (95% CI)"); ax.grid(axis="x", alpha=0.25)
ax.set_title("Breakpoint burden after removing artifact-prone breakpoints (N = 908)", fontweight="bold", fontsize=10.5)
save(fig, "FigS_artifact_filters")

# ---- HRD summary (B com sexo)
hf = pd.read_csv(os.path.join(V17, "hrd", "hrd_frequency_validation.tsv"), sep="\t")
fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.6), gridspec_kw=dict(width_ratios=[1, 1.15]))
xx = np.arange(len(hf)); a1.bar(xx - 0.19, hf.This_study_pct, 0.38, color="#2171B5", label="This study"); a1.bar(xx + 0.19, hf.Skerget_2024_pct, 0.38, color="#9E9E9E", label="Skerget et al. 2024")
a1.set_xticks(xx); a1.set_xticklabels(hf.Chromosome); a1.set_ylabel("Trisomy frequency (%)"); a1.legend(frameon=False, fontsize=8.5); a1.grid(axis="y", alpha=0.25)
a1.set_title("A) Trisomy frequencies", fontweight="bold")
hm = [("HRD alone", d, ["HRD"]), ("+ log10(BP_total)", d, ["HRD", "log10_BP_std"]), ("+ log10(BP_total) + age + sex", d, ["HRD", "log10_BP_std", "age_z", "male"]),
      ("+ ISS + BP_total>1128 + age + sex", e, ["HRD", "ISS", "BP_high", "age_z", "male"])]
for i, (lab, df_, cols) in enumerate(hm):
    s = fit(df_, cols).summary.loc["HRD"]; yy = -i
    a2.errorbar(s["exp(coef)"], yy, xerr=[[s["exp(coef)"] - s["exp(coef) lower 95%"]], [s["exp(coef) upper 95%"] - s["exp(coef)"]]], fmt="o", color=COL["HRD"], capsize=3, lw=1.6, ms=7)
    a2.text(1.12, yy, f"{s['exp(coef)']:.2f} ({s['exp(coef) lower 95%']:.2f}–{s['exp(coef) upper 95%']:.2f})  {pfmt(s['p'])}", va="center", fontsize=8, family="DejaVu Sans Mono")
a2.set_yticks(-np.arange(len(hm))); a2.set_yticklabels([h[0] for h in hm], fontsize=8.5); a2.axvline(1, color="gray", ls="--", lw=1); a2.set_xlim(0.4, 1.6)
a2.set_xlabel("HR for hyperdiploidy (95% CI)"); a2.grid(axis="x", alpha=0.25); a2.set_title("B) Hyperdiploidy and overall survival", fontweight="bold")
plt.tight_layout(); save(fig, "FigS_hrd_summary")

# ---- sensitivity summary (cores corrigidas; dados do V17, log-rank não ajustado)
dist = pd.read_csv(os.path.join(V17, "sensitivity", "distribution_per_scenario.tsv"), sep="\t").set_index("Scenario")
sr = pd.read_csv(os.path.join(V17, "sensitivity", "sensitivity_results.tsv"), sep="\t")
CC = {"HomoDel": "#08306B", "Loss": "#4292C6", "Neutral": "#E0E0E0", "Gain": "#FB6A4A", "HighAmp": "#99000D", "Uncertain": "#FFF3B0"}
fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.4), gridspec_kw=dict(width_ratios=[1, 1.25]))
order_s = ["Chaves_2026", "Skerget_2024", "Talevich_2016"]
for i, sname in enumerate(order_s):
    left = 0
    for k in CC:
        v = dist.loc[sname, k]; a1.barh(-i, v, left=left, color=CC[k], edgecolor="white", label=k if i == 0 else None); left += v
a1.set_yticks([0, -1, -2]); a1.set_yticklabels([SCHEME[s][0] for s in order_s]); a1.set_xlabel("% of CNV segments"); a1.set_xlim(0, 100)
a1.legend(ncol=6, fontsize=8, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.18)); a1.set_title("A) Segment classes by scheme", fontweight="bold")
piv = sr.pivot(index="Scenario", columns="Metric", values="p_value").loc[order_s]
im = a2.imshow(-np.log10(piv.values), cmap="YlOrRd", vmin=0, vmax=3, aspect="auto")
for (i, j), v in np.ndenumerate(piv.values): a2.text(j, i, f"{v:.3f}", ha="center", va="center", fontsize=8, color="white" if -np.log10(v) > 1.8 else "black")
a2.set_xticks(range(piv.shape[1])); a2.set_xticklabels(piv.columns, rotation=30, ha="right", fontsize=8.5); a2.set_yticks(range(3)); a2.set_yticklabels([SCHEME[s][0] for s in order_s])
fig.colorbar(im, ax=a2, label="-log10(log-rank p)"); a2.set_title("B) Log-rank p (above vs below median), unadjusted", fontweight="bold")
plt.tight_layout(); save(fig, "FigS_sensitivity_summary")
print("Done:", OUT)

# ---- KM por cluster (2 grupos, solução final do V17)
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test
ca = pd.read_csv(os.path.join(V17, "cluster_assignments.tsv"), sep="\t")
ccol = [c for c in ca.columns if "cluster" in c.lower()][0]
z = d.merge(ca[["Participant_ID", ccol]], on="Participant_ID")
bt_ = z.groupby(ccol).BP_total.median(); hi = bt_.idxmax()
z["grp"] = np.where(z[ccol] == hi, "High instability", "Low instability")
fig, ax = plt.subplots(figsize=(7, 5))
for g, col in [("Low instability", "#1565C0"), ("High instability", "#D32F2F")]:
    s = z[z.grp == g]; KaplanMeierFitter().fit(s.time / 30.44, s.event, label=f"{g} (n = {len(s)}, events = {int(s.event.sum())})").plot_survival_function(ax=ax, color=col, ci_alpha=0.15)
a, b = z[z.grp == "High instability"], z[z.grp == "Low instability"]
p = logrank_test(a.time, b.time, a.event, b.event).p_value
ax.set_xlabel("Months"); ax.set_ylabel("Overall survival probability"); ax.set_ylim(0, 1.02); ax.grid(alpha=0.25)
ax.set_title(f"Overall survival by instability cluster (log-rank {pfmt(p)})", fontweight="bold", fontsize=10.5); ax.legend(fontsize=8.5, frameon=False, loc="lower left")
save(fig, "FigS_KM_clusters")

# ---- Fig. 3: KM por ISS e por BP_total > 1128, com números em risco
from lifelines.plotting import add_at_risk_counts
fig, (a1, a2) = plt.subplots(1, 2, figsize=(12.5, 5.6))
kms = []
for st, col in [(1, "#2E7D32"), (2, "#F57C00"), (3, "#C62828")]:
    s = e[e.ISS == st]; k = KaplanMeierFitter(label=f"ISS {'I' * st if st < 3 else 'III'}").fit(s.time / 30.44, s.event); k.plot_survival_function(ax=a1, color=col, ci_alpha=0.12); kms.append(k)
from lifelines.statistics import multivariate_logrank_test
pA = multivariate_logrank_test(e.time, e.ISS, e.event).p_value
add_at_risk_counts(*kms, ax=a1, rows_to_show=["At risk"], fontsize=8)
a1.set_title(f"A) ISS stage (N = {len(e)}; log-rank {pfmt(pA)})", fontweight="bold", fontsize=10.5)
kms = []
for g, col, lab in [(0, "#1565C0", "BP_total ≤ 1128"), (1, "#D32F2F", "BP_total > 1128")]:
    s = d[d.BP_high == g]; k = KaplanMeierFitter(label=lab).fit(s.time / 30.44, s.event); k.plot_survival_function(ax=a2, color=col, ci_alpha=0.12); kms.append(k)
pB = logrank_test(d.time[d.BP_high == 1], d.time[d.BP_high == 0], d.event[d.BP_high == 1], d.event[d.BP_high == 0]).p_value
add_at_risk_counts(*kms, ax=a2, rows_to_show=["At risk"], fontsize=8)
a2.set_title(f"B) Breakpoint burden (N = {len(d)}; log-rank {pfmt(pB)})", fontweight="bold", fontsize=10.5)
for a in (a1, a2):
    a.set_ylim(0, 1.02); a.set_xlabel("Months"); a.set_ylabel("Overall survival probability"); a.grid(alpha=0.25); a.legend(loc="lower left", fontsize=9, frameon=False)
plt.tight_layout(); save(fig, "Fig_KM_ISS_BP")
