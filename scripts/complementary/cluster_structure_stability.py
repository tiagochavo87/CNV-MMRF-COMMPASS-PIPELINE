"""
Caracterizacao e estabilidade dos clusters de instabilidade genomica
(reproduz a celula 27 do pipeline V17 e aprofunda a analise).

Responde a duas perguntas:
  (1) Que diferencas estruturais separam os clusters? -> perfil por feature + Cliff's delta
  (2) Quao consistentes sao as assinaturas?           -> silhueta, ARI entre algoritmos, ARI bootstrap

Uso (PowerShell / VSCode), a partir da pasta results/:
    python analise_clusters.py
"""

import os
import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import AgglomerativeClustering, KMeans
from sklearn.metrics import silhouette_score, adjusted_rand_score
from scipy.stats import mannwhitneyu

# ------------------------------------------------------------------
# Config
# ------------------------------------------------------------------
RES_DIR = os.path.dirname(os.path.abspath(__file__))
PRED = os.path.join(RES_DIR, "prediction_dataset_top50_bins1Mb.tsv")

# mesmas 7 features e mesmo pre-processamento da celula 27 (log1p + StandardScaler, Ward)
FEATS = ["BP_total", "BP_unique", "BP_entropy_chr", "BP_gini_chr",
         "HotspotCount_P95", "HotspotScore_topK", "HotspotEntropy"]
K = 2
N_BOOT = 200
SUBSAMPLE = 0.8
SEED = 42

rng = np.random.default_rng(SEED)

# ------------------------------------------------------------------
# Dados + clustering base
# ------------------------------------------------------------------
d = pd.read_csv(PRED, sep="\t")
keep = ["Participant_ID"] + FEATS + [c for c in ("time", "event") if c in d.columns]
X = d[keep].dropna(subset=FEATS).reset_index(drop=True).copy()

Xl = np.log1p(X[FEATS].values.astype(float))
Xs = StandardScaler().fit_transform(Xl)
base = AgglomerativeClustering(n_clusters=K, linkage="ward").fit_predict(Xs)
X["cluster"] = base

# rotula o cluster de maior burden como "high" para leitura
med_bp = X.groupby("cluster")["BP_total"].median()
high = int(med_bp.idxmax())
label = {high: "high_instability", 1 - high: "low_instability"}
sizes = X["cluster"].value_counts().sort_index()

print("=== Tamanhos ===")
for c in sorted(X["cluster"].unique()):
    print(f"  cluster {c} ({label[c]}): n={sizes[c]} ({100*sizes[c]/len(X):.1f}%)")

# ------------------------------------------------------------------
# (1) Perfil estrutural por feature + tamanho de efeito (Cliff's delta)
# ------------------------------------------------------------------
def cliffs_delta(a, b):
    a = np.asarray(a); b = np.asarray(b)
    gt = (a[:, None] > b[None, :]).sum()
    lt = (a[:, None] < b[None, :]).sum()
    return (gt - lt) / (len(a) * len(b))

rows = []
for f in FEATS:
    c0 = X.loc[X.cluster == 0, f].values
    c1 = X.loc[X.cluster == 1, f].values
    _, p = mannwhitneyu(c0, c1)
    rows.append({
        "feature": f,
        "median_c0": np.median(c0),
        "median_c1": np.median(c1),
        "ratio_c0_c1": (np.median(c0) / np.median(c1)) if np.median(c1) != 0 else np.nan,
        "cliffs_delta": cliffs_delta(c0, c1),
        "MWU_p": p,
    })
prof = pd.DataFrame(rows)
print("\n=== (1) Perfil estrutural por feature ===")
print(prof.round(4).to_string(index=False))

# ------------------------------------------------------------------
# (2) Consistencia / estabilidade
# ------------------------------------------------------------------
sil = silhouette_score(Xs, base)
km = KMeans(n_clusters=K, n_init=10, random_state=0).fit_predict(Xs)
ari_algo = adjusted_rand_score(base, km)

aris = []
n = len(Xs)
for _ in range(N_BOOT):
    idx = rng.choice(n, int(SUBSAMPLE * n), replace=False)
    lab = AgglomerativeClustering(n_clusters=K, linkage="ward").fit_predict(Xs[idx])
    aris.append(adjusted_rand_score(base[idx], lab))
aris = np.array(aris)

print("\n=== (2) Estabilidade ===")
print(f"  Silhueta (k={K}, Ward): {sil:.3f}")
print(f"  ARI Ward vs KMeans:     {ari_algo:.3f}")
print(f"  ARI bootstrap ({int(SUBSAMPLE*100)}%, {N_BOOT}x): "
      f"mediana={np.median(aris):.3f}  IQR=[{np.percentile(aris,25):.3f}, {np.percentile(aris,75):.3f}]")

# curva de silhueta 2..6 (justifica k=2)
sil_curve = {}
for k in range(2, 7):
    lab = AgglomerativeClustering(n_clusters=k, linkage="ward").fit_predict(Xs)
    sil_curve[k] = silhouette_score(Xs, lab)
print("  Silhueta por k:", {k: round(v, 3) for k, v in sil_curve.items()})

# ------------------------------------------------------------------
# Salva TSVs
# ------------------------------------------------------------------
prof.to_csv(os.path.join(RES_DIR, "cluster_feature_profile.tsv"), sep="\t", index=False)
pd.DataFrame({
    "metric": ["silhouette_k2", "ARI_ward_vs_kmeans", "ARI_bootstrap_median",
               "ARI_bootstrap_q25", "ARI_bootstrap_q75"],
    "value": [sil, ari_algo, np.median(aris), np.percentile(aris, 25), np.percentile(aris, 75)],
}).to_csv(os.path.join(RES_DIR, "cluster_stability.tsv"), sep="\t", index=False)
print("\n[OK] TSVs salvos: cluster_feature_profile.tsv, cluster_stability.tsv")

# ------------------------------------------------------------------
# Figura: (A) heatmap de centroides z-score  (B) estabilidade
# ------------------------------------------------------------------
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    Z = pd.DataFrame(Xs, columns=FEATS)
    Z["cluster"] = base
    cent = Z.groupby("cluster")[FEATS].mean()  # z-score medio por feature
    cent = cent.loc[[c for c in [high, 1 - high]]]  # high em cima
    ylabels = [label[c] for c in cent.index]

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(12, 4.4),
                                   gridspec_kw={"width_ratios": [2.2, 1]})

    im = axA.imshow(cent.values, cmap="RdBu_r", vmin=-1.3, vmax=1.3, aspect="auto")
    axA.set_xticks(range(len(FEATS)))
    axA.set_xticklabels(FEATS, rotation=40, ha="right", fontsize=9)
    axA.set_yticks(range(len(ylabels)))
    axA.set_yticklabels(ylabels, fontsize=10)
    for i in range(cent.shape[0]):
        for j in range(cent.shape[1]):
            v = cent.values[i, j]
            axA.text(j, i, f"{v:+.2f}", ha="center", va="center",
                     fontsize=9, fontweight="bold",
                     color="white" if abs(v) > 0.8 else "black")
    axA.set_title("A. Cluster centroids (standardized mean per feature)")
    fig.colorbar(im, ax=axA, fraction=0.025, pad=0.02, label="z-score")

    # painel B: estabilidade
    metrics = ["Silhouette", "ARI Ward/KMeans", "ARI bootstrap\n(median)"]
    vals = [sil, ari_algo, np.median(aris)]
    cols = ["#9AA7B8" if v < 0.6 else "#2E5496" for v in vals]
    axB.bar(range(len(metrics)), vals, color=cols, width=0.6)
    axB.axhline(0.6, color="#C0392B", ls="--", lw=0.9)
    axB.set_xticks(range(len(metrics)))
    axB.set_xticklabels(metrics, fontsize=9)
    axB.set_ylim(0, 1)
    axB.set_ylabel("Agreement / separation")
    for i, v in enumerate(vals):
        axB.text(i, v + 0.02, f"{v:.2f}", ha="center", fontsize=10, fontweight="bold")
    axB.set_title("B. Cluster stability")

    fig.suptitle(f"Genomic-instability clusters (n={len(X)}): structure and stability",
                 fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    out_png = os.path.join(RES_DIR, "cluster_structure_stability.png")
    fig.savefig(out_png, dpi=200)
    print(f"[OK] Figura salva: {out_png}")
except Exception as e:
    print(f"[WARN] Figura nao gerada ({e}).")
