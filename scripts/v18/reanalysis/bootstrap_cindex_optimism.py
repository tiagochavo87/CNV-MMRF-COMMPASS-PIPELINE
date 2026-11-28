"""Harrell optimism correction of the C-index, re-selecting the BP_total cutpoint in each bootstrap replicate.

Manuscript item: Supplementary Table S8 (optimism-corrected C-index, 200 replicates) and the bootstrap ΔC
quoted in the Results.

Inputs:  $COMMPASS_RESULTS/survival_features_merged.tsv, hrd/hrd_classification.tsv, os_df_patient_level.tsv
Outputs: $COMMPASS_OUT/bootstrap_cindex/bootstrap_blocks.jsonl (one line per block of replicates),
         cindex_optimism.tsv and cindex_optimism.txt (after aggregation)
Usage:   run in blocks, then aggregate:
             for s in 1 2 3 4; do SEED=$s NB=50 python bootstrap_cindex_optimism.py; done
             AGG=1 python bootstrap_cindex_optimism.py
         The blocks used in the manuscript are in manuscript_tables/v18/bootstrap_blocks.jsonl; copy that file to
         the output folder and run with AGG=1 to reproduce the published numbers.
Paths are set in _paths.py.
"""
import os, json, warnings, numpy as np, pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test
from lifelines.utils import concordance_index
from _paths import RES, out_dir
warnings.filterwarnings("ignore")
OUT = out_dir("bootstrap_cindex")
J = os.path.join(OUT, "bootstrap_blocks.jsonl")
M = {"M1_ISS": ["ISS"], "M4_ISS_BPhigh": ["ISS", "BP_high"], "ref_ISS_age_sex": ["ISS", "age_z", "male"],
     "ref_ISS_HRD_age_sex": ["ISS", "HRD", "age_z", "male"], "M5_ISS_BPhigh_HRD_age_sex": ["ISS", "BP_high", "HRD", "age_z", "male"]}
def load():
    sf = pd.read_csv(os.path.join(RES, "survival_features_merged.tsv"), sep="\t"); sf = sf[sf.BP_total.notna()]
    hrd = pd.read_csv(os.path.join(RES, "hrd", "hrd_classification.tsv"), sep="\t")[["Participant_ID", "HRD_status"]]
    iss = pd.read_csv(os.path.join(RES, "os_df_patient_level.tsv"), sep="\t", low_memory=False)[["Participant_ID", "diagnoses.iss_stage"]]
    d = sf.merge(hrd, on="Participant_ID").merge(iss, on="Participant_ID")
    d["ISS"] = d["diagnoses.iss_stage"].map({"I": 1, "II": 2, "III": 3}); d = d.dropna(subset=["ISS"]).reset_index(drop=True)
    d["HRD"] = (d.HRD_status == "HRD").astype(int); d["male"] = (d.sex == "male").astype(int)
    d["age_z"] = (d.age - d.age.mean()) / d.age.std(); d["BP_high"] = (d.BP_total > 1128).astype(int)
    return d
def fit(df, cols): return CoxPHFitter().fit(df[["time", "event"] + cols], "time", "event")
def cidx(f, df, cols): return concordance_index(df.time, -f.predict_partial_hazard(df[cols]).values.ravel(), df.event)
def pick_cut(df):
    best = None
    for q in range(10, 91, 5):
        c = np.percentile(df.BP_total, q); g = df.BP_total > c
        s = logrank_test(df.time[g], df.time[~g], df.event[g], df.event[~g]).test_statistic
        if best is None or s > best[0]: best = (s, c)
    return best[1]
d = load()
if os.environ.get("AGG"):
    opt = {}; dC = {}
    for l in open(J):
        j = json.loads(l)
        for k, v in j["opt"].items(): opt.setdefault(k, []).extend(v)
        for k, v in j["dC"].items(): dC.setdefault(k, []).extend(v)
    L = [f"B = {len(opt['M1_ISS'])} bootstrap replicates; cutpoint re-selected in each replicate (percentiles 10–90, largest log-rank)"]
    rows = []
    for k, cols in M.items():
        app = fit(d, cols).concordance_index_; o = float(np.mean(opt[k]))
        L.append(f"{k:32s} apparent C={app:.4f}  optimism={o:.4f}  corrected C={app-o:.4f}")
        rows.append(dict(model=k, C_apparent=app, optimism=o, C_corrected=app - o))
    for k, v in dC.items():
        L.append(f"ΔC {k}: mean {np.mean(v):.4f}; 95% CI {np.percentile(v,2.5):.4f} to {np.percentile(v,97.5):.4f}")
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "cindex_optimism.tsv"), sep="\t", index=False)
    open(os.path.join(OUT, "cindex_optimism.txt"), "w", encoding="utf-8").write("\n".join(L)); print("\n".join(L))
else:
    rng = np.random.default_rng(int(os.environ.get("SEED", 1))); NB = int(os.environ.get("NB", 50))
    opt = {k: [] for k in M}; dC = {"M5_vs_M1": [], "M5_vs_ref_ISS_HRD_age_sex": [], "M4_vs_M1": []}
    for b in range(NB):
        bs = d.sample(len(d), replace=True, random_state=int(rng.integers(1e9))).reset_index(drop=True)
        cut = pick_cut(bs); bs["BP_high"] = (bs.BP_total > cut).astype(int); dd = d.copy(); dd["BP_high"] = (dd.BP_total > cut).astype(int)
        cb = {}
        for k, cols in M.items():
            f = fit(bs, cols); cb[k] = cidx(f, bs, cols); opt[k].append(cb[k] - cidx(f, dd, cols))
        dC["M5_vs_M1"].append(cb["M5_ISS_BPhigh_HRD_age_sex"] - cb["M1_ISS"])
        dC["M5_vs_ref_ISS_HRD_age_sex"].append(cb["M5_ISS_BPhigh_HRD_age_sex"] - cb["ref_ISS_HRD_age_sex"])
        dC["M4_vs_M1"].append(cb["M4_ISS_BPhigh"] - cb["M1_ISS"])
    open(J, "a").write(json.dumps({"seed": int(os.environ.get("SEED", 1)), "opt": opt, "dC": dC}) + "\n"); print("block ok", NB)
