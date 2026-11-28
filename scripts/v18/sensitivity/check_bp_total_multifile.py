#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
check_bp_total_multifile.py

Manuscript item: serial-sample check in the Results (why one sample per patient).

Sensitivity check for BP_total: 83 of the 908 patients have 2-5 Copy Number
Segment files, and the pipeline sums high-confidence segments over all of them.
This script recomputes the breakpoint burden per file and refits the Cox models
with one value per patient (single-file patients only, min, max, mean per file).

Usage (PowerShell):
    python .\\check_bp_total_multifile.py --segments "<...>\\combined_cnvs.txt" `
        --clinical "<...>\\os_df_patient_level.tsv" --hrd "<...>\\hrd_classification.tsv"
"""
import argparse
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter

CUT = 1128  # BP_total cut-off used in the manuscript

ap = argparse.ArgumentParser()
ap.add_argument("--segments", required=True)
ap.add_argument("--clinical", required=True)
ap.add_argument("--hrd", required=True)
ap.add_argument("--out", default="bp_total_multifile_cox.tsv")
a = ap.parse_args()

s = pd.read_csv(a.segments, sep="\t", usecols=["Segment_Mean", "file_id", "Participant_ID"])
hc = s[(s.Segment_Mean <= -0.5) | (s.Segment_Mean > 0.5)]          # high-confidence classes
pf = hc.groupby(["Participant_ID", "file_id"]).size().mul(2).rename("bp_file").reset_index()
g = pf.groupby("Participant_ID").bp_file
bp = pd.DataFrame({"n_files": g.size(), "bp_sum": g.sum(), "bp_min": g.min(),
                   "bp_max": g.max(), "bp_mean": g.mean()}).reset_index()

o = pd.read_csv(a.clinical, sep="\t")
h = pd.read_csv(a.hrd, sep="\t")[["Participant_ID", "HRD_status"]]
d = o[["Participant_ID", "time", "event", "age", "demographic.gender",
       "diagnoses.iss_stage"]].merge(bp, on="Participant_ID").merge(h, on="Participant_ID")
d["male"] = (d["demographic.gender"] == "male").astype(float)
d["hrd"] = (d.HRD_status == "HRD").astype(float)
d["iss"] = d["diagnoses.iss_stage"].map({"I": 1, "II": 2, "III": 3})
d["multi"] = (d.n_files > 1).astype(float)
d["age_z"] = (d.age - d.age.mean()) / d.age.std()
for k in ["bp_sum", "bp_min", "bp_max", "bp_mean"]:
    d["high_" + k] = (d[k] > CUT).astype(float)
    z = np.log10(d[k])
    d["l_" + k] = (z - z.mean()) / z.std()

print("files per patient:", d.n_files.value_counts().sort_index().to_dict())
print(d.groupby("multi").agg(n=("event", "size"), death_rate=("event", "mean"),
                             pct_bp_high=("high_bp_sum", "mean")).round(3))

rows = []
def cox(df, cols, label):
    x = df[["time", "event"] + cols].dropna()
    x = x[x.time > 0]
    r = CoxPHFitter().fit(x, "time", "event").summary.loc[cols[0]]
    rows.append({"model": label, "n": len(x), "events": int(x.event.sum()),
                 "HR": r["exp(coef)"], "CI95_low": r["exp(coef) lower 95%"],
                 "CI95_high": r["exp(coef) upper 95%"], "p": r["p"]})

full = ["iss", "hrd", "age_z", "male"]
cox(d, ["high_bp_sum"] + full, "BP_high, sum over files (manuscript)")
cox(d, ["high_bp_sum", "multi"] + full, "BP_high, sum over files + multi-file indicator")
cox(d[d.n_files == 1], ["high_bp_sum"] + full, "BP_high, single-file patients only")
cox(d, ["high_bp_min"] + full, "BP_high, smallest file per patient")
cox(d, ["high_bp_max"] + full, "BP_high, largest file per patient")
cox(d, ["high_bp_mean"] + full, "BP_high, mean per file")
adj = ["hrd", "age_z", "male"]
cox(d, ["l_bp_sum"] + adj, "log10(BP) per SD, sum over files (manuscript)")
cox(d[d.n_files == 1], ["l_bp_sum"] + adj, "log10(BP) per SD, single-file patients only")
cox(d, ["l_bp_min"] + adj, "log10(BP) per SD, smallest file per patient")
cox(d, ["l_bp_max"] + adj, "log10(BP) per SD, largest file per patient")
cox(d, ["l_bp_mean"] + adj, "log10(BP) per SD, mean per file")
cox(d, ["multi", "age_z", "male"], "multi-file indicator alone (age + sex)")
res = pd.DataFrame(rows)
res.to_csv(a.out, sep="\t", index=False)
print(res.round(4).to_string(index=False))
