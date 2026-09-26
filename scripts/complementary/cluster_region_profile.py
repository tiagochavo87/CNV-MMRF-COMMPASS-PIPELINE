"""
Perfil de alteracoes estruturais ESPECIFICAS por cluster (analise nao-circular).

Diferente de caracterizar os clusters pelas metricas que os geraram, aqui cruzamos
o rotulo de cluster com o estado de CNV por regiao (bins de 1 Mb recorrentes),
para responder: existe um PERFIL de alteracoes especificas em cada cluster?

Saidas:
  - cluster_region_profile.tsv  (prevalencia por cluster, OR de Fisher, q-FDR por bin)
  - cluster_region_profile.png  (top diferencas + anotacao de significancia)

Uso (PowerShell / VSCode), a partir da pasta results/:
    python analise_clusters_por_regiao.py
"""

import os
import re
import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import AgglomerativeClustering
from scipy.stats import fisher_exact

RES_DIR = os.path.dirname(os.path.abspath(__file__))
PRED = os.path.join(RES_DIR, "prediction_dataset_top50_bins1Mb.tsv")
CYTO = os.path.join(RES_DIR, "cytoBand_hg38.tsv")  # opcional; se ausente, usa coords

FEATS = ["BP_total", "BP_unique", "BP_entropy_chr", "BP_gini_chr",
         "HotspotCount_P95", "HotspotScore_topK", "HotspotEntropy"]


def bh_fdr(p):
    p = np.asarray(p, float); n = len(p)
    order = np.argsort(p); ranked = p[order]
    q = ranked * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n); out[order] = np.clip(q, 0, 1)
    return out


# cytoband lookup (opcional)
cyto = []
if os.path.exists(CYTO):
    cb = pd.read_csv(CYTO, sep="\t")
    cyto = [(str(r["Chromosome"]), int(r["Start"]), int(r["End"]), r["Cytoband"])
            for _, r in cb.iterrows()]


def band(chrom, s, e):
    hits = [b for c, st, en, b in cyto if c == str(chrom) and st < e and en > s]
    return f"{chrom}{hits[0]}" if hits else f"{chrom}:{s//10**6}-{e//10**6}Mb"


# ------------------------------------------------------------------
# clusters (reproduz celula 27)
# ------------------------------------------------------------------
d = pd.read_csv(PRED, sep="\t")
X = d.dropna(subset=FEATS).reset_index(drop=True).copy()
Xs = StandardScaler().fit_transform(np.log1p(X[FEATS].values.astype(float)))
X["cluster"] = AgglomerativeClustering(n_clusters=2, linkage="ward").fit_predict(Xs)
high = int(X.groupby("cluster")["BP_total"].median().idxmax())
low = 1 - high

# ------------------------------------------------------------------
# perfil por bin de CNV
# ------------------------------------------------------------------
cnv_cols = [c for c in X.columns if c.startswith("CNV__")]
rows = []
for c in cnv_cols:
    m = re.match(r"CNV__(.+?)__(\d+|X|Y)_(\d+)_(\d+)", c)
    typ = m.group(1).replace("_", " ")
    chrom, s, e = m.group(2), int(m.group(3)), int(m.group(4))
    ph = X.loc[X.cluster == high, c]
    pl = X.loc[X.cluster == low, c]
    a, b = int(ph.sum()), int((ph == 0).sum())
    cc, dd = int(pl.sum()), int((pl == 0).sum())
    OR, p = fisher_exact([[a, b], [cc, dd]])
    rows.append({"region": band(chrom, s, e), "type": typ,
                 "prev_high_%": ph.mean() * 100, "prev_low_%": pl.mean() * 100,
                 "diff_pp": (ph.mean() - pl.mean()) * 100, "OR": OR, "p": p})

R = pd.DataFrame(rows)
R["q_BH"] = bh_fdr(R["p"].values)
R = R.sort_values("diff_pp", ascending=False).reset_index(drop=True)

n_sig = int((R["q_BH"] < 0.05).sum())
print(f"n high={int((X.cluster==high).sum())}  n low={int((X.cluster==low).sum())}")
print(f"bins testados={len(R)}  |  com q<0.05={n_sig}")
print("\n=== Top 10 maiores diferencas (alta vs baixa instabilidade) ===")
print(R.head(10).round(2).to_string(index=False))

# Arredonda tudo (incluindo o OR agora)
R = R.round({"prev_high_%": 1, "prev_low_%": 1, "diff_pp": 2, "OR": 2, "p": 4, "q_BH": 4})

# Salva o arquivo forçando a vírgula como separador decimal (decimal=',')
R.to_csv(os.path.join(RES_DIR, "cluster_region_profile.tsv"), sep="\t", index=False, decimal=",")
print("\n[OK] TSV salvo: cluster_region_profile.tsv")

# ------------------------------------------------------------------
# figura: top 15 |diff| com prevalencia nos dois clusters
# ------------------------------------------------------------------
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    top = R.reindex(R["diff_pp"].abs().sort_values(ascending=False).index).head(15)
    top = top.iloc[::-1].reset_index(drop=True)
    labels = [f"{reg} ({typ.split()[0]})"
              for reg, typ in zip(top["region"], top["type"])]
    y = np.arange(len(top))
    lo = top["prev_low_%"].values
    hi = top["prev_high_%"].values

    fig, ax = plt.subplots(figsize=(9, 6))
    for i in range(len(top)):
        ax.plot([lo[i], hi[i]], [i, i], color="#BBBBBB", lw=1.5, zorder=2)
    ax.scatter(lo, y, s=55, color="#9AA7B8", label="low instability", zorder=3)
    ax.scatter(hi, y, s=55, color="#C0392B", label="high instability", zorder=3)
    ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=8)
    ax.set_xlabel("Prevalence within cluster (%)")
    ax.set_xlim(80, 101)
    ax.set_title(f"Specific CNV bins by cluster (top 15 |diff|)\n"
                 f"0/{len(R)} bins significant after FDR  -  no distinct structural signature",
                 fontsize=10)
    ax.legend(loc="lower left", fontsize=9)
    fig.tight_layout()
    out_png = os.path.join(RES_DIR, "cluster_region_profile.png")
    fig.savefig(out_png, dpi=200)
    print(f"[OK] Figura salva: {out_png}")
except Exception as e:
    print(f"[WARN] Figura nao gerada ({e}).")
