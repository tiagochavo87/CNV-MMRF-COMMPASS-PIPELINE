"""Supplementary Figure S10: CDKN2C inactivation and overall survival (N = 907), two definitions: (A) strict allelic
loss (copy number only); (B) combined inactivation (copy number + LoF). Kaplan-Meier with statsmodels.

Inputs:  V18 os_df_patient_level.tsv and selecao_amostras_908.tsv; tumor suppressor gene outputs in
         V18_uma_amostra_por_paciente/08_complementares/tsg_corrigido_907/ (ab1_*/ab2_* per-patient and Cox tables)
Outputs: FigS10_V20.png in the working directory
Usage:   python figS10_cdkn2c_km.py
"""
import os
COMMPASS_ROOT = os.environ.get("COMMPASS_ROOT", ".")  # local copy of the project folder (see scripts/v18/README.md)
import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from statsmodels.duration.survfunc import SurvfuncRight
V = COMMPASS_ROOT + "/V18_uma_amostra_por_paciente"
T = V + "/08_complementares/tsg_corrigido_907/"
cl = pd.read_csv(V + "/05_resultados_pipeline/results/os_df_patient_level.tsv", sep="\t", low_memory=False)
sel = set(pd.read_csv(V + "/01_entrada/selecao_amostras_908.tsv", sep="\t").Participant_ID)
cl = cl[cl.Participant_ID.isin(sel) & (cl.time > 0)][["Participant_ID", "time", "event"]].rename(columns={"Participant_ID": "pid"})
cl["years"] = cl.time / 365.25
print("N", len(cl))
fmt = lambda v: "< 0.001" if v < 0.001 else f"= {v:.3f}"
lab = {"WT": "Wild-type", "Monoallelic": "Monoallelic", "Biallelic": "Biallelic"}
col = {"WT": "#27AE60", "Monoallelic": "#E67E22", "Biallelic": "#C0392B"}
fig, axes = plt.subplots(1, 2, figsize=(11, 5.6), dpi=300)
for ax, (pp, cx, L, title) in zip(axes, [("ab1_perda_alelica_per_patient.tsv", "ab1_perda_alelica_cox.tsv", "A", "strict allelic loss (copy number only)"),
                                         ("ab2_inativacao_combinada_per_patient.tsv", "ab2_inativacao_combinada_cox.tsv", "B", "combined inactivation (copy number + LoF)")]):
    p = pd.read_csv(T + pp, sep="\t"); r = pd.read_csv(T + cx, sep="\t").query("Gene == 'CDKN2C'").iloc[0]
    g = cl.merge(p[p.gene == "CDKN2C"][["pid", "status"]].drop_duplicates("pid"), on="pid", how="left").fillna({"status": "WT"})
    for st in ["WT", "Monoallelic", "Biallelic"]:
        x = g[g.status == st]; sf = SurvfuncRight(x.years, x.event)
        t = np.r_[0, sf.surv_times]; s = np.r_[1, sf.surv_prob]; k = t <= 4
        ax.step(np.r_[t[k], 4], np.r_[s[k], s[k][-1]], where="post", color=col[st], lw=1.8, label=f"{lab[st]} (n = {len(x)})")
    ax.set_xlim(0, 4); ax.set_ylim(0, 1.02); ax.set_xlabel("Time (years)"); ax.set_ylabel("Overall survival")
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    ax.set_title(f"({L}) CDKN2C, {title}", loc="left", fontweight="bold", fontsize=10.5)
    ax.text(0.03, 0.04, f"Biallelic: HR {r.HR_Bi:.2f}, p {fmt(r.p_Bi)}, q {fmt(r.q_Bi)}\nMonoallelic: HR {r.HR_Mono:.2f}, p {fmt(r.p_Mono)}, q {fmt(r.q_Mono)}",
            transform=ax.transAxes, fontsize=8, va="bottom")
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
fig.tight_layout(); fig.savefig("FigS10_V20.png"); print("ok")
