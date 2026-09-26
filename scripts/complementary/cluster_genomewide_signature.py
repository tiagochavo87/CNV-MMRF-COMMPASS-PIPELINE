"""
Assinatura estrutural genome-wide que distingue os clusters de instabilidade.

Diferente da analise restrita aos 50 bins recorrentes (todos quase universais,
sem poder discriminativo), aqui varremos TODO o genoma em bins de 1 Mb a partir
do arquivo de segmentos, testando cada bin (prevalencia >=5%) entre os clusters.

Responde de forma definitiva: existe um perfil de alteracoes especificas por cluster?

Saidas:
  - genomewide_cluster_bins.tsv         (todos os bins testados: prev, OR, q)
  - genomewide_cluster_signature.png    (perfil por cromossomo)

Uso (PowerShell / VSCode), a partir da pasta results/:
    python analise_assinatura_genomewide.py
"""

import os
from collections import defaultdict
import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import AgglomerativeClustering
from scipy.stats import fisher_exact

RES_DIR = os.path.dirname(os.path.abspath(__file__))
PRED = os.path.join(RES_DIR, "prediction_dataset_top50_bins1Mb.tsv")
SEG = os.path.join(RES_DIR, "combined_cnvs_filtrado_somatica.txt")

FEATS = ["BP_total", "BP_unique", "BP_entropy_chr", "BP_gini_chr",
         "HotspotCount_P95", "HotspotScore_topK", "HotspotEntropy"]
BIN = 1_000_000
MIN_PREV = 0.05   # testa apenas bins presentes em >=5% da coorte


def bh_fdr(pv):
    pv = np.asarray(pv, float); n = len(pv)
    o = np.argsort(pv); r = pv[o]
    q = r * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n); out[o] = np.clip(q, 0, 1)
    return out


# ------------------------------------------------------------------
# clusters (reproduz celula 27)
# ------------------------------------------------------------------
P = pd.read_csv(PRED, sep="\t").dropna(subset=FEATS).reset_index(drop=True)
Xs = StandardScaler().fit_transform(np.log1p(P[FEATS].values.astype(float)))
P["cluster"] = AgglomerativeClustering(n_clusters=2, linkage="ward").fit_predict(Xs)
high = int(P.groupby("cluster")["BP_total"].median().idxmax())
cl = dict(zip(P["Participant_ID"], P["cluster"]))
Hset = {k for k, v in cl.items() if v == high}
Lset = {k for k, v in cl.items() if v != high}
nH, nL = len(Hset), len(Lset)
print(f"clusters: high n={nH}  low n={nL}")

# ------------------------------------------------------------------
# matriz presenca por (tipo, cromossomo, bin) -> pacientes
# ------------------------------------------------------------------
df = pd.read_csv(SEG, sep="\t",
                 usecols=["Chromosome", "Start", "End", "Participant_ID", "CNV_Type_Ajustado"])
df = df[df["Participant_ID"].isin(cl)].copy()
df["Chromosome"] = df["Chromosome"].astype(str)

pres = defaultdict(set)
for chrom, s, e, pid, typ in df.itertuples(index=False):
    for bi in range(int(s) // BIN, int(e) // BIN + 1):
        pres[(typ, chrom, bi)].add(pid)
print(f"celulas (tipo,bin): {len(pres)}")

# ------------------------------------------------------------------
# teste por bin
# ------------------------------------------------------------------
npat = len(cl)
rows = []
for (typ, chrom, bi), pset in pres.items():
    if len(pset) < MIN_PREV * npat:
        continue
    a = len(pset & Hset); c = len(pset & Lset)
    b = nH - a; d = nL - c
    OR, pv = fisher_exact([[a, b], [c, d]])
    rows.append({"type": typ, "chrom": chrom, "bin_mb": bi,
                 "prev_high": a / nH * 100, "prev_low": c / nL * 100,
                 "diff_pp": a / nH * 100 - c / nL * 100, "OR": OR, "p": pv})
R = pd.DataFrame(rows)
R["q"] = bh_fdr(R["p"].values)
R.to_csv(os.path.join(RES_DIR, "genomewide_cluster_bins.tsv"), sep="\t", index=False)

nsig = int((R["q"] < 0.05).sum())
print(f"bins testados (prev>={int(MIN_PREV*100)}%): {len(R)}  |  q<0.05: {nsig}")
print(f"direcao: del mais frequente no cluster instavel em "
      f"{int((R[R['q']<0.05]['diff_pp']>0).sum())}/{nsig} bins significativos")
print("\n=== Top 12 maiores diferencas ===")
top = R.reindex(R["diff_pp"].abs().sort_values(ascending=False).index).head(12)
print(top[["type", "chrom", "bin_mb", "prev_high", "prev_low", "diff_pp", "OR", "q"]].round(3).to_string(index=False))

# ------------------------------------------------------------------
# figura: perfil por cromossomo (Loss 1 copy, sinal principal)
# ------------------------------------------------------------------
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    order = [str(i) for i in range(1, 23)] + ["X", "Y"]
    loss = R[R["type"] == "Loss (1 copy)"]
    med = loss.groupby("chrom")["diff_pp"].median().reindex(order)
    nsig_c = (R[(R["q"] < 0.05) & (R["type"] == "Loss (1 copy)")]
              .groupby("chrom").size().reindex(order).fillna(0))

    fig, ax = plt.subplots(figsize=(11, 4.5))
    cols = ["#C0392B" if v > 5 else "#9AA7B8" for v in med.values]
    ax.bar(range(len(order)), med.values, color=cols, width=0.7)
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(range(len(order))); ax.set_xticklabels(order, fontsize=9)
    ax.set_ylabel("Median Δ prevalence (high − low), %\nLoss (1 copy)")
    ax.set_xlabel("Chromosome")
    ax.set_title("Genome-wide structural signature distinguishing the clusters\n"
                 f"{nsig}/{len(R)} bins significant after FDR; del(13q)/del(14q) dominate",
                 fontsize=10)
    for i in range(len(order)):
        if med.values[i] > 5:
            ax.text(i, med.values[i] + 0.6, f"{int(nsig_c.values[i])}",
                    ha="center", fontsize=7, fontweight="bold")
    fig.tight_layout()
    out_png = os.path.join(RES_DIR, "genomewide_cluster_signature.png")
    fig.savefig(out_png, dpi=200)
    print(f"\n[OK] Figura salva: {out_png}")
except Exception as e:
    print(f"[WARN] Figura nao gerada ({e}).")
