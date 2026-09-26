"""Harrell optimism correction of the C-index, re-selecting the BP_total cutpoint in every replicate.

The cutpoint (BP_total > 1128) was chosen on the same data, so apparent C-indices are optimistic.
In each bootstrap replicate the cutpoint is re-chosen among the 10th–90th percentiles (step 5; largest
log-rank statistic), all models are refitted, and optimism = C(replicate) − C(original sample).

Run in blocks (useful on machines with short time limits), then aggregate:
    SEED=1 NB=50 python 02_bootstrap_cindex_optimism.py   (repeat with SEED=2..4)
    AGG=1 python 02_bootstrap_cindex_optimism.py
Outputs: outputs/post_pipeline/bootstrap_cindex/.
"""
import os, sys, json, warnings
from pathlib import Path
import numpy as np, pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test
from lifelines.utils import concordance_index
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config import out_dir, load_clinical, iss_subset
warnings.filterwarnings("ignore")
OUT = out_dir("bootstrap_cindex"); J = OUT / "bootstrap_blocks.jsonl"
M = {"M1_ISS": ["ISS"], "M4_ISS_BPhigh": ["ISS", "BP_high"], "ref_ISS_age_sex": ["ISS", "age_z", "male"],
     "ref_ISS_HRD_age_sex": ["ISS", "HRD", "age_z", "male"], "M5_ISS_BPhigh_HRD_age_sex": ["ISS", "BP_high", "HRD", "age_z", "male"]}
def fit(df, cols): return CoxPHFitter().fit(df[["time", "event"] + cols], "time", "event")
def cidx(f, df, cols): return concordance_index(df.time, -f.predict_partial_hazard(df[cols]).values.ravel(), df.event)
def pick_cut(df):
    best = None
    for q in range(10, 91, 5):
        c = np.percentile(df.BP_total, q); g = df.BP_total > c
        s = logrank_test(df.time[g], df.time[~g], df.event[g], df.event[~g]).test_statistic
        if best is None or s > best[0]: best = (s, c)
    return best[1]
d = iss_subset(load_clinical()).reset_index(drop=True)
if os.environ.get("AGG"):
    opt, dC = {}, {}
    for line in open(J):
        j = json.loads(line)
        for k, v in j["opt"].items(): opt.setdefault(k, []).extend(v)
        for k, v in j["dC"].items(): dC.setdefault(k, []).extend(v)
    rows, lines = [], [f"B = {len(opt['M1_ISS'])} bootstrap replicates"]
    for k, cols in M.items():
        app = fit(d, cols).concordance_index_; o = float(np.mean(opt[k]))
        rows.append(dict(model=k, C_apparent=app, optimism=o, C_corrected=app - o))
        lines.append(f"{k:30s} apparent={app:.4f} optimism={o:.4f} corrected={app - o:.4f}")
    for k, v in dC.items(): lines.append(f"dC {k}: mean {np.mean(v):.4f}; 95% CI {np.percentile(v, 2.5):.4f} to {np.percentile(v, 97.5):.4f}")
    pd.DataFrame(rows).to_csv(OUT / "cindex_optimism.tsv", sep="\t", index=False)
    (OUT / "cindex_optimism.txt").write_text("\n".join(lines), encoding="utf-8"); print("\n".join(lines))
else:
    seed = int(os.environ.get("SEED", 1)); rng = np.random.default_rng(seed); NB = int(os.environ.get("NB", 50))
    opt = {k: [] for k in M}; dC = {"M5_vs_M1": [], "M5_vs_ref_ISS_HRD_age_sex": [], "M4_vs_M1": []}
    for _ in range(NB):
        bs = d.sample(len(d), replace=True, random_state=int(rng.integers(1e9))).reset_index(drop=True)
        cut = pick_cut(bs); bs["BP_high"] = (bs.BP_total > cut).astype(int); dd = d.copy(); dd["BP_high"] = (dd.BP_total > cut).astype(int)
        cb = {}
        for k, cols in M.items():
            f = fit(bs, cols); cb[k] = cidx(f, bs, cols); opt[k].append(cb[k] - cidx(f, dd, cols))
        dC["M5_vs_M1"].append(cb["M5_ISS_BPhigh_HRD_age_sex"] - cb["M1_ISS"])
        dC["M5_vs_ref_ISS_HRD_age_sex"].append(cb["M5_ISS_BPhigh_HRD_age_sex"] - cb["ref_ISS_HRD_age_sex"])
        dC["M4_vs_M1"].append(cb["M4_ISS_BPhigh"] - cb["M1_ISS"])
    with open(J, "a") as fh: fh.write(json.dumps({"seed": seed, "opt": opt, "dC": dC}) + "\n")
    print("block done:", NB, "replicates")
