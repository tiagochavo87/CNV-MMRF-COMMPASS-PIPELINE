#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
baseline_sample_only.py (originally reanalysis_baseline_sample.py)

Manuscript item: baseline-visit-only sensitivity analysis (885 patients) quoted in the Results.

Re-runs the main survival models with ONE sample per patient: the visit-1
(diagnosis) sample, bone marrow preferred over peripheral blood. The visit and
tissue come from the GDC aliquot name in the first column of each raw segment
file (e.g. MMRF_2581_1_BM_CD138pos_T1_KHWGL_L13353 -> visit 1, BM).

Outputs: baseline_patient_table.tsv, baseline_cox_models.tsv, baseline_cutpoints.tsv

Usage (PowerShell):
    python .\\baseline_sample_only.py --segments "<...>\\combined_cnvs.txt" `
        --sample-map "<...>\\file_sample_map.tsv" `
        --clinical "<...>\\os_df_patient_level.tsv" --hrd "<...>\\hrd_classification.tsv"
"""
import argparse
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test

CUT = 1128
CHR_LEN = {"3": 198295559, "5": 181538259, "7": 159345973, "9": 138394717,
           "11": 135086622, "15": 101991189, "19": 58617616, "21": 46709983}  # hg38
UNIQ_1Q = [(150_600_000, 155_100_000), (156_600_000, 198_700_000)]   # unique 1q
SEG_1Q32 = (206_155_001, 206_387_000)

ap = argparse.ArgumentParser()
ap.add_argument("--segments", required=True)
ap.add_argument("--sample-map", required=True)
ap.add_argument("--clinical", required=True)
ap.add_argument("--hrd", required=True)
ap.add_argument("--out-dir", default=".")
a = ap.parse_args()

seg = pd.read_csv(a.segments, sep="\t", dtype={"Chromosome": str})
seg["Chromosome"] = seg["Chromosome"].str.replace("chr", "", regex=False)
smap = pd.read_csv(a.sample_map, sep="\t", dtype={"visit": int})
seg = seg.merge(smap[["source_file", "visit", "tissue"]], on="source_file", how="left")
assert seg["visit"].notna().all(), "segment rows without a sample mapping"

# ---- per-file features -------------------------------------------------
seg["len"] = seg.End - seg.Start + 1
hc = seg[(seg.Segment_Mean <= -0.5) | (seg.Segment_Mean > 0.5)]
files = seg.groupby("source_file").agg(Participant_ID=("Participant_ID", "first"),
                                       visit=("visit", "first"), tissue=("tissue", "first"))
files["bp"] = 2 * hc.groupby("source_file").size().reindex(files.index).fillna(0)

# trisomies: fraction of the chromosome with log2 > 0.3 (>= 0.5 -> trisomy)
g = seg[(seg.Segment_Mean > 0.3) & seg.Chromosome.isin(CHR_LEN)]
fr = g.groupby(["source_file", "Chromosome"])["len"].sum().unstack(fill_value=0)
fr = fr.reindex(files.index).fillna(0)
for c, L in CHR_LEN.items():
    fr[c] = fr.get(c, 0) / L
files["n_trisomies"] = (fr[list(CHR_LEN)] >= 0.5).sum(axis=1)
files["hrd"] = (files.n_trisomies >= 2).astype(float)

# 1q gain: length-weighted mean log2 over unique 1q >= 0.3
c1 = seg[seg.Chromosome == "1"]
num = pd.Series(0.0, index=files.index); den = pd.Series(0.0, index=files.index)
for s, e in UNIQ_1Q:
    x = c1[(c1.End >= s) & (c1.Start <= e)].copy()
    ov = (np.minimum(x.End, e) - np.maximum(x.Start, s) + 1).clip(lower=0)
    num = num.add((ov * x.Segment_Mean).groupby(x.source_file).sum(), fill_value=0)
    den = den.add(ov.groupby(x.source_file).sum(), fill_value=0)
files["log2_1q"] = num / den
files["gain1q"] = (files.log2_1q >= 0.3).astype(float)
ex = c1[(c1.Start == SEG_1Q32[0]) & (c1.End == SEG_1Q32[1]) &
        (c1.Segment_Mean <= -0.5) & (c1.Segment_Mean > -1.5)]
files["loss_1q32"] = files.index.isin(ex.source_file).astype(float)

# ---- choose one file per patient ---------------------------------------
files = files.reset_index()
files["tissue_rank"] = (files.tissue != "BM").astype(int)
first = files.sort_values(["Participant_ID", "visit", "tissue_rank"]).drop_duplicates("Participant_ID")
first = first.rename(columns={"visit": "visit_used"})
n_files = files.groupby("Participant_ID").size().rename("n_files")
bp_sum = files.groupby("Participant_ID").bp.sum().rename("bp_sum")
pt = first.merge(n_files, on="Participant_ID").merge(bp_sum, on="Participant_ID")

cli = pd.read_csv(a.clinical, sep="\t")
old = pd.read_csv(a.hrd, sep="\t")[["Participant_ID", "HRD_status", "n_trisomies_odd"]]
d = cli[["Participant_ID", "time", "event", "age", "demographic.gender",
         "diagnoses.iss_stage"]].merge(pt, on="Participant_ID").merge(old, on="Participant_ID")
d["male"] = (d["demographic.gender"] == "male").astype(float)
d["iss"] = d["diagnoses.iss_stage"].map({"I": 1, "II": 2, "III": 3})
d["hrd_old"] = (d.HRD_status == "HRD").astype(float)
d["age_z"] = (d.age - d.age.mean()) / d.age.std()
d = d[d.time > 0]

single = d[d.n_files == 1]
print(f"patients: {len(d)}   visit used: {d.visit_used.value_counts().sort_index().to_dict()}")
print(f"HRD recomputed vs pipeline, single-file patients: agreement "
      f"{(single.hrd == single.hrd_old).mean():.4f} (n={len(single)})")
print(f"HRD baseline-sample: {d.hrd.mean():.3f}   pipeline (merged files): {d.hrd_old.mean():.3f}")

rows = []
def cox(df, cols, label, cohort):
    x = df[["time", "event"] + cols].dropna()
    s = CoxPHFitter().fit(x, "time", "event").summary
    for c in cols[: (2 if cols[0] in ("loss_1q32",) else 1)] + [k for k in cols if k in ("hrd", "gain1q", "iss") and k != cols[0]]:
        r = s.loc[c]
        rows.append({"cohort": cohort, "model": label, "term": c, "n": len(x),
                     "events": int(x.event.sum()), "HR": r["exp(coef)"],
                     "CI95_low": r["exp(coef) lower 95%"],
                     "CI95_high": r["exp(coef) upper 95%"], "p": r["p"]})

def block(df, cohort):
    df = df.copy()
    z = np.log10(df.bp); df["l_bp"] = (z - z.mean()) / z.std()
    df["bp_high"] = (df.bp > CUT).astype(float)
    cox(df, ["bp_high", "age_z", "male"], "BP>1128 + age + sex", cohort)
    cox(df, ["bp_high", "iss"], "BP>1128 + ISS", cohort)
    cox(df, ["bp_high", "iss", "hrd", "age_z", "male"], "BP>1128 + ISS + HRD + age + sex (full)", cohort)
    cox(df, ["l_bp", "hrd", "age_z", "male"], "log10(BP) per SD + HRD + age + sex", cohort)
    cox(df, ["l_bp", "iss", "hrd", "age_z", "male"], "log10(BP) per SD + ISS + HRD + age + sex", cohort)
    cox(df, ["gain1q", "iss", "hrd", "age_z", "male", "l_bp"], "gain 1q + ISS + HRD + age + sex + log10(BP)", cohort)
    cox(df, ["loss_1q32", "gain1q", "age_z", "male"], "1q32.1 loss + gain 1q + age + sex", cohort)
    cox(df, ["loss_1q32", "age_z"], "1q32.1 loss + age (as in manuscript)", cohort)
    # cut-point scan, 17 candidates from P10 to P90, Bonferroni
    out = []
    for q in np.linspace(0.10, 0.90, 17):
        c = df.bp.quantile(q); hi = df.bp > c
        p = logrank_test(df.time[hi], df.time[~hi], df.event[hi], df.event[~hi]).p_value
        out.append({"cohort": cohort, "percentile": round(q * 100, 1), "cutpoint": c,
                    "n_high": int(hi.sum()), "logrank_p": p, "p_bonferroni": min(p * 17, 1)})
    return pd.DataFrame(out)

base = d[d.visit_used == 1]
cp = pd.concat([block(base, "A. visit-1 sample only"),
                block(d, "B. earliest available sample (all 908)")])
d2 = d.copy(); d2["bp"] = d2.bp_sum; d2["hrd"] = d2.hrd_old
block(d2, "C. manuscript (files summed, pipeline HRD)")
res = pd.DataFrame(rows)
res.to_csv(f"{a.out_dir}/baseline_cox_models.tsv", sep="\t", index=False)
cp.to_csv(f"{a.out_dir}/baseline_cutpoints.tsv", sep="\t", index=False)
d.drop(columns=["tissue_rank"]).to_csv(f"{a.out_dir}/baseline_patient_table.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200)
print(res.round(4).to_string(index=False))
print("\nBP_total (baseline sample): median %.0f, IQR %.0f-%.0f, range %d-%d" % (
    base.bp.median(), base.bp.quantile(.25), base.bp.quantile(.75), base.bp.min(), base.bp.max()))
print("BP>1128: %.1f%% of baseline cohort;  gain 1q: %.1f%%;  1q32.1 loss call: %.1f%%" % (
    100 * (base.bp > CUT).mean(), 100 * base.gain1q.mean(), 100 * base.loss_1q32.mean()))
print("\ncut-point scan, cohort A (best 6):")
print(cp[cp.cohort.str.startswith("A")].sort_values("logrank_p").head(6).round(4).to_string(index=False))
