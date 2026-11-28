"""Does BP_total remain prognostic after removing breakpoints suspected to be artifacts?

Manuscript item: Supplementary Table S6 (data for Supplementary Figure S7).
Filters: (A) 8p23.1 segmental-duplication blocks (REPD 7.0–8.5 Mb; REPP 12.0–13.0 Mb);
(B) breakpoints at identical coordinates shared by >= 50 patients (recurrent segmentation boundaries, typical of
segmental duplications, germline CNV and low mappability); (C) homozygous deletions < 10 kb; (D) chromosomes X
and Y; (E) B + C + D combined.
Models: log10(BP) + HRD + age + sex in the full cohort, and log10(filtered BP) added to ISS + HRD + age + sex.

Inputs:  $COMMPASS_SEGMENTS (classified segment table); $COMMPASS_RESULTS/survival_features_merged.tsv,
         hrd/hrd_classification.tsv, os_df_patient_level.tsv
Outputs: $COMMPASS_OUT/artifact_sensitivity/bp_total_artifact_filters.tsv
Usage:   python artifact_sensitivity.py
Paths are set in _paths.py.
"""
import os, warnings, numpy as np, pandas as pd
from scipy import stats
from lifelines import CoxPHFitter
from _paths import RES, SEGMENTS, out_dir
warnings.filterwarnings("ignore")
OUT = out_dir("artifact_sensitivity")
HC = ["Loss (1 copy)", "Homozygous deletion (0 copies)", "Gain (3 copies)", "High-level amplification (≥4 copies)"]
s = pd.read_csv(SEGMENTS, sep="\t", usecols=["Chromosome", "Start", "End", "Participant_ID", "CNV_Type_Ajustado"],
                dtype={"Chromosome": str})
s = s[s.CNV_Type_Ajustado.isin(HC)].copy()
s["small_homdel"] = s.CNV_Type_Ajustado.str.startswith("Homozygous") & ((s.End - s.Start) < 10_000)
bp = pd.concat([s[["Participant_ID", "Chromosome", "Start", "small_homdel"]].rename(columns={"Start": "pos"}),
                s[["Participant_ID", "Chromosome", "End", "small_homdel"]].rename(columns={"End": "pos"})], ignore_index=True)
shared = bp.groupby(["Chromosome", "pos"]).Participant_ID.transform("nunique")
bp["shared50"] = shared >= 50
bp["segdup8p"] = (bp.Chromosome == "8") & (((bp.pos >= 7_000_000) & (bp.pos < 8_500_000)) | ((bp.pos >= 12_000_000) & (bp.pos < 13_000_000)))
bp["sexchr"] = bp.Chromosome.isin(["X", "Y"])
filters = {"original": np.zeros(len(bp), bool), "A_no_8p23.1_segdup": bp.segdup8p.values,
           "B_no_breakpoints_shared_50+": bp.shared50.values, "C_no_homdel_<10kb": bp.small_homdel.values,
           "D_no_X_Y": bp.sexchr.values, "E_B+C+D": (bp.shared50 | bp.small_homdel | bp.sexchr).values}
sf = pd.read_csv(os.path.join(RES, "survival_features_merged.tsv"), sep="\t"); sf = sf[sf.BP_total.notna()]
hrd = pd.read_csv(os.path.join(RES, "hrd", "hrd_classification.tsv"), sep="\t")[["Participant_ID", "HRD_status"]]
iss = pd.read_csv(os.path.join(RES, "os_df_patient_level.tsv"), sep="\t", low_memory=False)[["Participant_ID", "diagnoses.iss_stage"]]
d = sf.merge(hrd, on="Participant_ID").merge(iss, on="Participant_ID")
d["HRD"] = (d.HRD_status == "HRD").astype(int); d["male"] = (d.sex == "male").astype(int)
d["age_z"] = (d.age - d.age.mean()) / d.age.std(); d["ISS"] = d["diagnoses.iss_stage"].map({"I": 1, "II": 2, "III": 3})
rows = []
for name, mask in filters.items():
    b = bp[~mask].groupby("Participant_ID").size().rename("BPf")
    z = d.merge(b, left_on="Participant_ID", right_index=True, how="left"); z["BPf"] = z.BPf.fillna(0)
    z["l"] = np.log10(z.BPf.clip(lower=1)); z["l"] = (z.l - z.l.mean()) / z.l.std()
    c = CoxPHFitter().fit(z[["time", "event", "l", "HRD", "age_z", "male"]], "time", "event"); r = c.summary.loc["l"]
    e = z.dropna(subset=["ISS"]).copy(); e["hi"] = (e.BPf > e.BPf.median()).astype(int)
    f0 = CoxPHFitter().fit(e[["time", "event", "ISS", "HRD", "age_z", "male"]], "time", "event")
    f1 = CoxPHFitter().fit(e[["time", "event", "ISS", "HRD", "age_z", "male", "l"]], "time", "event")
    chi = 2 * (f1.log_likelihood_ - f0.log_likelihood_); r1 = f1.summary.loc["l"]
    rows.append(dict(filter=name, breakpoints_removed_pct=round(100 * mask.mean(), 1),
                     corr_with_original_BP=round(np.corrcoef(np.log10(z.BPf.clip(lower=1)), np.log10(z.BP_total))[0, 1], 3),
                     HR_log10BP_adj_HRD_age_sex=round(r["exp(coef)"], 3), CI95=f"{r['exp(coef) lower 95%']:.2f}–{r['exp(coef) upper 95%']:.2f}", p=round(r["p"], 4),
                     HR_log10BP_adj_ISS_HRD_age_sex=round(r1["exp(coef)"], 3), p_ISS=round(r1["p"], 4), LRT_over_ISS_HRD_age_sex_p=round(stats.chi2.sf(chi, 1), 4)))
t = pd.DataFrame(rows); print(t.to_string(index=False)); t.to_csv(os.path.join(OUT, "bp_total_artifact_filters.tsv"), sep="\t", index=False)
