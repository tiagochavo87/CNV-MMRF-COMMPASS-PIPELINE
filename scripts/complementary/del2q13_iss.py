"""
Analise direcional: del(2q13) [bin 2:111000000-112000000, Loss/1 copia] x estadiamento ISS
Reconstroi a tabela de contingencia 2x3 e os residuos padronizados de Pearson
a partir dos arquivos de saida do pipeline V17 (sem rodar o notebook).

Uso (PowerShell / VSCode):
    python analise_2q13_iss.py

Ajuste RES_DIR para o seu diretorio de resultados, se necessario.
"""

import os
import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency

# ------------------------------------------------------------------
# 1) Caminhos (ajuste se preciso). Usa o prediction_dataset, que ja
#    traz a feature do bin 2q13 e o ISS no mesmo arquivo paciente-nivel.
# ------------------------------------------------------------------
RES_DIR = os.path.dirname(os.path.abspath(__file__))
PRED = os.path.join(RES_DIR, "prediction_dataset_top50_bins1Mb.tsv")

VAR = "CNV__Loss_1_copy__2_111000000_112000000"   # del(2q13) heterozigota
STAGE = "diagnoses.iss_stage"

# IMPORTANTE: o chi-quadrado reportado no pipeline (chi2=6,39; p=0,040; n=880)
# corresponde ao subconjunto de pacientes com BP_total valido. Sem esse filtro,
# o teste roda sobre n=967 e da chi2=2,27; p=0,32. Aplicamos o mesmo filtro aqui
# para reproduzir exatamente o resultado da Tabela do suplementar.
BP_FILTER_COL = "BP_total"

BAD = {"", "nan", "none", "null", "unknown", "not reported", "not applicable",
       "na", "n/a", "unspecified", "missing", "not available"}

# ------------------------------------------------------------------
# 2) Carrega e limpa
# ------------------------------------------------------------------
df = pd.read_csv(PRED, sep="\t")

d = df[[VAR, STAGE, BP_FILTER_COL]].copy()
d["_stage_"] = d[STAGE].astype(str).str.strip()
d.loc[d["_stage_"].str.lower().isin(BAD), "_stage_"] = np.nan
d = d[d[BP_FILTER_COL].notna()]                    # <-- reproduz o n=880
d = d.dropna(subset=[VAR, "_stage_"])
d[VAR] = d[VAR].astype(int)

# ------------------------------------------------------------------
# 3) Contingencia 2x3 (ISS x presenca da delecao) + qui-quadrado
# ------------------------------------------------------------------
ct = pd.crosstab(d["_stage_"], d[VAR])
ct = ct.reindex(columns=[0, 1], fill_value=0)
ct.columns = ["sem_del", "com_del"]

chi2, pval, dof, exp = chi2_contingency(ct.values)
resid = (ct.values - exp) / np.sqrt(exp)   # residuos padronizados de Pearson

resid_df = pd.DataFrame(resid, index=ct.index, columns=ct.columns).round(3)
prev = (ct["com_del"] / ct.sum(axis=1) * 100).round(1)

# ------------------------------------------------------------------
# 4) Saida em texto
# ------------------------------------------------------------------
print("=== Contingencia (ISS x del 2q13) ===")
print(ct)
print(f"\nchi2 = {chi2:.4f} | gl = {dof} | p = {pval:.4f} | n = {int(ct.values.sum())}")
print("\n=== Residuos padronizados de Pearson ===")
print(resid_df)
print("\n=== Prevalencia da delecao por estagio (%) ===")
print(prev.to_string())
print(f"\nPrevalencia global: {d[VAR].sum()}/{len(d)} = {100*d[VAR].mean():.1f}%")

# interpretacao automatica da direcao
flat = resid_df.abs().stack()
imax = flat.idxmax()
print(f"\nMaior |residuo|: {flat.max():.3f} na celula ISS {imax[0]} / {imax[1]}")
if flat.max() < 2:
    print(" -> nenhuma celula com |residuo|>2: sem direcao relevante.")
else:
    sinal = "excesso" if resid_df.loc[imax[0], imax[1]] > 0 else "deficit"
    print(f" -> sinal: {sinal} de pacientes na celula ISS {imax[0]} / {imax[1]} "
          f"(residuo {resid_df.loc[imax[0], imax[1]]:+.2f}).")

# ------------------------------------------------------------------
# 5) Salva TSV consolidado
# ------------------------------------------------------------------
out_tsv = os.path.join(RES_DIR, "del2q13_x_iss_contingencia_residuos.tsv")
exp_df = pd.DataFrame(exp, index=ct.index, columns=["esp_sem_del", "esp_com_del"]).round(2)
final = pd.concat([ct, exp_df, resid_df.add_prefix("resid_"),
                   prev.rename("prev_del_%")], axis=1)
final.to_csv(out_tsv, sep="\t")
print(f"\n[OK] TSV salvo: {out_tsv}")

# ------------------------------------------------------------------
# 6) Figura para o suplementar (barras de prevalencia + residuos)
# ------------------------------------------------------------------
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    stages = list(ct.index)
    x = np.arange(len(stages))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4.2))

    # panel A: deletion prevalence by stage (label inside bar, bold)
    ax1.bar(x, [prev[s] for s in stages], color="#2E5496", width=0.6)
    ax1.set_xticks(x); ax1.set_xticklabels([f"ISS {s}" for s in stages])
    ax1.set_ylabel("del(2q13) prevalence (%)")
    ax1.set_ylim(0, 100)
    for i, s in enumerate(stages):
        ax1.text(i, prev[s] - 6, f"{prev[s]:.1f}%", ha="center", va="top",
                 fontsize=11, fontweight="bold", color="white")
    ax1.set_title("A. Prevalence by stage")

    # panel B: standardized residuals (cell with deletion present), bold value inside/near bar
    rv = [resid_df.loc[s, "com_del"] for s in stages]
    colors = ["#C0392B" if abs(v) >= 2 else "#9AA7B8" for v in rv]
    ax2.bar(x, rv, color=colors, width=0.6)
    ax2.axhline(0, color="black", lw=0.8)
    ax2.axhline(2, color="#C0392B", ls="--", lw=0.8)
    ax2.axhline(-2, color="#C0392B", ls="--", lw=0.8)
    ax2.set_xticks(x); ax2.set_xticklabels([f"ISS {s}" for s in stages])
    ax2.set_ylabel("Standardized residual (deletion-present cell)")
    for i, v in enumerate(rv):
        off = -0.08 if v >= 0 else 0.08
        va = "top" if v >= 0 else "bottom"
        ax2.text(i, v + off, f"{v:+.2f}", ha="center", va=va,
                 fontsize=11, fontweight="bold",
                 color="white" if abs(v) >= 2 else "black")
    ax2.set_title("B. Pearson residuals")

    fig.suptitle(f"del(2q13) vs ISS  |  chi2={chi2:.2f}; df={dof}; p={pval:.4f}; n={int(ct.values.sum())}",
                 fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.95])

    out_png = os.path.join(RES_DIR, "del2q13_x_iss.png")
    fig.savefig(out_png, dpi=200)
    print(f"[OK] Figura salva: {out_png}")
except Exception as e:
    print(f"[WARN] Figura nao gerada ({e}).")
