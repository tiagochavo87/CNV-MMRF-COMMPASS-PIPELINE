"""Hotspot metrics by sex computed on all chromosomes and on autosomes only.

Uses the same definitions as notebook cell 12 (1 Mb windows; P95 threshold recomputed
within each chromosome set; top-50 windows; normalized Shannon entropy).
Outputs: outputs/post_pipeline/sex_metrics/.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config import PROC, HC_CLASSES, out_dir, load_clinical
OUT = out_dir("sex_metrics")
def entropy(v):
    v = np.asarray(v, float); v = v[v > 0]
    if len(v) <= 1: return 0.0
    p = v / v.sum(); return float(-(p * np.log(p)).sum() / np.log(len(p)))
def metrics(df):
    bp = pd.concat([df[["Participant_ID", "Chromosome", "Start"]].rename(columns={"Start": "pos"}), df[["Participant_ID", "Chromosome", "End"]].rename(columns={"End": "pos"})])
    bp["b"] = (bp.pos // 1_000_000) * 1_000_000
    wc = bp.groupby(["Participant_ID", "Chromosome", "b"]).size().rename("n").reset_index(); p95 = np.percentile(wc.n, 95); g = wc.groupby("Participant_ID").n
    return pd.DataFrame({"BP_total": bp.groupby("Participant_ID").size(), "HotspotCount_P95": g.apply(lambda s: (s >= p95).sum()),
                         "HotspotScore_topK": g.apply(lambda s: np.sort(s.values)[::-1][:50].sum()), "HotspotEntropy": g.apply(entropy)})
s = pd.read_csv(PROC / "combined_cnvs_classified_adjusted.tsv", sep="\t", usecols=["Chromosome", "Start", "End", "Participant_ID", "CNV_Type_Ajustado"], dtype={"Chromosome": str})
s = s[s.CNV_Type_Ajustado.isin(HC_CLASSES)]
sex = load_clinical().set_index("Participant_ID").sex; rows = []
for label, df in [("all", s), ("autosomes", s[~s.Chromosome.isin(["X", "Y"])])]:
    m = metrics(df); m["sex"] = m.index.map(sex); m = m[m.sex.notna()]
    t = []
    for k in ["BP_total", "HotspotCount_P95", "HotspotScore_topK", "HotspotEntropy"]:
        a, b = m[m.sex == "female"][k], m[m.sex == "male"][k]
        t.append(dict(chromosomes=label, metric=k, n_female=len(a), n_male=len(b), median_female=a.median(), median_male=b.median(), p=mannwhitneyu(a, b).pvalue))
    t = pd.DataFrame(t); o = np.argsort(t.p.values); q = t.p.values[o] * len(t) / np.arange(1, len(t) + 1)
    t.loc[t.index[o], "q_BH"] = np.clip(np.minimum.accumulate(q[::-1])[::-1], 0, 1); rows.append(t)
    m.to_csv(OUT / f"hotspot_metrics_per_patient_{label}.tsv", sep="\t")
res = pd.concat(rows); print(res.round(4).to_string(index=False)); res.to_csv(OUT / "sex_comparison_all_vs_autosomes.tsv", sep="\t", index=False)
