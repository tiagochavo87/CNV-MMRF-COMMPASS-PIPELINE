"""Survival models with sex included (V18 run, one sample per patient).

Manuscript items: Supplementary Table S7 (nested Cox models vs ISS), likelihood-ratio tests in Supplementary
Table S8, and the sensitivity-to-thresholds and 1q32.1 estimates quoted in the Results.

Background: in the V17 notebook the `sex` column did not reach the models of the HRD, non-linearity and
sensitivity sections (their clinical table only had `demographic.gender`), so models described as adjusted for
age and sex were adjusted for age only. This script refits those models from the notebook outputs without
changing any input.

Inputs:  $COMMPASS_RESULTS/survival_features_merged.tsv, hrd/hrd_classification.tsv, os_df_patient_level.tsv;
         $COMMPASS_SEGMENTS (classified segment table)
Outputs: $COMMPASS_OUT/sex_adjusted_models/cox_all_models_with_sex.tsv, lrt_iss_models.tsv, sex_adjusted_models_log.txt
Usage:   python sex_adjusted_models.py
Paths are set in _paths.py.
"""
import os, warnings, numpy as np, pandas as pd
from scipy import stats
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test
from _paths import RES, SEGMENTS, out_dir
warnings.filterwarnings("ignore")
OUT = out_dir("sex_adjusted_models")
LOG = []
def P(*a):
    s = " ".join(map(str, a)); LOG.append(s); print(s, flush=True)

# ---------------- data (same sources as the notebook)
sf = pd.read_csv(os.path.join(RES, "survival_features_merged.tsv"), sep="\t")
sf = sf[sf.BP_total.notna()].copy()
hrd = pd.read_csv(os.path.join(RES, "hrd", "hrd_classification.tsv"), sep="\t")[["Participant_ID", "HRD_status"]]
iss = pd.read_csv(os.path.join(RES, "os_df_patient_level.tsv"), sep="\t", low_memory=False)[["Participant_ID", "diagnoses.iss_stage"]]
d = sf.merge(hrd, on="Participant_ID").merge(iss, on="Participant_ID")
d["HRD"] = (d.HRD_status == "HRD").astype(int)
d["male"] = (d.sex == "male").astype(int)
d["ISS"] = d["diagnoses.iss_stage"].map({"I": 1, "II": 2, "III": 3})
d["log10_BP"] = np.log10(d.BP_total.clip(lower=1))
d["log10_BP_std"] = (d.log10_BP - d.log10_BP.mean()) / d.log10_BP.std()
d["BP_high"] = (d.BP_total > 1128).astype(int)
d["age_z"] = (d.age - d.age.mean()) / d.age.std()
d["Q"] = pd.qcut(d.BP_total, 4, labels=False) + 1
P(f"Cohort: N={len(d)}, events={int(d.event.sum())}, men={d.male.sum()}, women={(1-d.male).sum()}")

rows = []
def cox(df, cols, label):
    x = df[["time", "event"] + cols].dropna()
    c = CoxPHFitter().fit(x, "time", "event")
    for v in cols:
        s = c.summary.loc[v]
        rows.append(dict(analysis=label, variable=v, N=len(x), events=int(x.event.sum()),
                         HR=s["exp(coef)"], CI95_low=s["exp(coef) lower 95%"], CI95_high=s["exp(coef) upper 95%"],
                         p=s["p"], C_index=c.concordance_index_, logLik=c.log_likelihood_, n_params=len(cols)))
    return c

# ---------------- 1. BP_total: log10 scale and dichotomy (full cohort)
P("\n## 1. BP_total in the full cohort")
for cols, lab in [(["log10_BP_std"], "log10BP univariate"),
                  (["log10_BP_std", "HRD", "age_z", "male"], "log10BP + HRD + age + sex"),
                  (["BP_high"], "BP>1128 univariate"),
                  (["BP_high", "HRD", "age_z", "male"], "BP>1128 + HRD + age + sex"),
                  (["Q", "HRD", "age_z", "male"], "ordinal quartile + HRD + age + sex"),
                  (["BP_high", "HRD", "age_z"], "BP>1128 + HRD + age (as in V17)")]:
    c = cox(d, cols, lab); s = c.summary.loc[cols[0]]
    P(f"{lab:40s} HR={s['exp(coef)']:.3f} ({s['exp(coef) lower 95%']:.3f}–{s['exp(coef) upper 95%']:.3f}) p={s['p']:.4f} C={c.concordance_index_:.4f}")

# interactions
for inter, lab in [("HRD", "BP_total × HRD"), ("male", "BP_total × sex")]:
    x = d.copy(); x["inter"] = x.log10_BP_std * x[inter]
    c = cox(x, ["log10_BP_std", inter, "inter", "age_z"] + ([] if inter == "male" else ["male"]), f"interaction {lab}")
    P(f"interaction {lab}: p={c.summary.loc['inter','p']:.3f}")
# stratified by sex
for sx in ["male", "female"]:
    x = d[d.sex == sx]; c = cox(x, ["BP_high", "HRD", "age_z"], f"BP>1128 + HRD + age, {sx} only")
    s = c.summary.loc["BP_high"]
    P(f"{sx:6s} only (N={len(x)}): BP>1128 HR={s['exp(coef)']:.3f} ({s['exp(coef) lower 95%']:.3f}–{s['exp(coef) upper 95%']:.3f}) p={s['p']:.4f}")

# ---------------- 2. Comparison with ISS (patients with valid ISS)
P("\n## 2. Models with ISS (patients with valid ISS)")
e = d.dropna(subset=["ISS"]).copy()
e["age_z"] = (e.age - e.age.mean()) / e.age.std()
M = {"M1_ISS": ["ISS"], "M2_BPhigh": ["BP_high"], "M3_log10BP": ["log10_BP_std"],
     "M4_ISS_BPhigh": ["ISS", "BP_high"],
     "M5_ISS_BPhigh_HRD_age_sex": ["ISS", "BP_high", "HRD", "age_z", "male"],
     "ref_ISS_age_sex": ["ISS", "age_z", "male"],
     "ref_ISS_HRD_age_sex": ["ISS", "HRD", "age_z", "male"],
     "M5b_ISS_log10BP_HRD_age_sex": ["ISS", "log10_BP_std", "HRD", "age_z", "male"]}
F = {k: cox(e, v, k) for k, v in M.items()}
for k, c in F.items(): P(f"{k:34s} C={c.concordance_index_:.4f} logLik={c.log_likelihood_:.3f}")
P(F["M5_ISS_BPhigh_HRD_age_sex"].summary[["exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]].round(4).to_string())
lrt = []
for a, b in [("M4_ISS_BPhigh", "M1_ISS"), ("M5_ISS_BPhigh_HRD_age_sex", "M1_ISS"),
             ("M5_ISS_BPhigh_HRD_age_sex", "ref_ISS_age_sex"),
             ("M5_ISS_BPhigh_HRD_age_sex", "ref_ISS_HRD_age_sex"),
             ("M5b_ISS_log10BP_HRD_age_sex", "ref_ISS_HRD_age_sex")]:
    df_ = len(M[a]) - len(M[b]); chi = 2 * (F[a].log_likelihood_ - F[b].log_likelihood_)
    lrt.append(dict(model=a, versus=b, chi2=chi, df=df_, p=stats.chi2.sf(chi, df_),
                    C_model=F[a].concordance_index_, C_ref=F[b].concordance_index_))
    P(f"LRT {a} vs {b}: chi2={chi:.2f}, df={df_}, p={stats.chi2.sf(chi, df_):.4g}; ΔC={F[a].concordance_index_-F[b].concordance_index_:+.4f}")
pd.DataFrame(lrt).to_csv(os.path.join(OUT, "lrt_iss_models.tsv"), sep="\t", index=False)

# ---------------- 3. Sensitivity to classification thresholds, adjusted for sex
P("\n## 3. Threshold sensitivity (BP_total recomputed under each scheme)")
SC = {"Chaves_2026": (-1.5, -0.5, -0.2, 0.2, 0.5, 1.0), "Skerget_2024": (-2.32, -0.1613, -0.1613, 0.1613, 0.1613, 2.32),
      "Talevich_2016": (-1.1, -0.25, -0.25, 0.2, 0.2, 0.7)}
seg = pd.read_csv(SEGMENTS, sep="\t", usecols=["Participant_ID", "Segment_Mean"])
x = seg.Segment_Mean.values
for name, (hd, l1, n0, n1, g1, amp) in SC.items():
    neutral = (x >= n0) & (x <= n1)
    hc = (x <= hd) | (x < l1) | (x >= amp) | ((x > g1) & ~neutral)
    hc &= ~neutral & ~np.isnan(x)
    bp = seg[hc].groupby("Participant_ID").size().mul(2).rename("BP_s")
    z = d.merge(bp, left_on="Participant_ID", right_index=True, how="left")
    z["log10s"] = np.log10(z.BP_s.clip(lower=1)); z["log10s"] = (z.log10s - z.log10s.mean()) / z.log10s.std()
    med = z.BP_s.median(); z["high_med"] = (z.BP_s > med).astype(int)
    lr = logrank_test(z.time[z.high_med == 1], z.time[z.high_med == 0], z.event[z.high_med == 1], z.event[z.high_med == 0]).p_value
    c = cox(z, ["log10s", "HRD", "age_z", "male"], f"sens {name}: log10BP + HRD + age + sex"); s = c.summary.loc["log10s"]
    same = "" if name != "Chaves_2026" else f" (matches pipeline BP_total: {bool((z.BP_s == z.BP_total).all())})"
    P(f"{name:14s} log-rank above vs below median p={lr:.4f}; adjusted Cox HR={s['exp(coef)']:.3f} ({s['exp(coef) lower 95%']:.3f}–{s['exp(coef) upper 95%']:.3f}) p={s['p']:.4f}{same}")

# ---------------- 4. 1q32.1 locus adjusted for sex
P("\n## 4. 1q32.1 adjusted for age and sex")
s1 = pd.read_csv(SEGMENTS, sep="\t", usecols=["Chromosome", "Start", "End", "Participant_ID", "CNV_Type_Ajustado"],
                 dtype={"Chromosome": str})
car = set(s1[(s1.Chromosome == "1") & (s1.Start == 206155001) & (s1.End == 206387000)
             & (s1.CNV_Type_Ajustado == "Loss (1 copy)")].Participant_ID)
z = d.copy(); z["loss_1q32"] = z.Participant_ID.isin(car).astype(int)
P(f"1q32.1 carriers: {z.loss_1q32.sum()}/{len(z)}")
c0 = cox(z, ["loss_1q32", "age_z"], "1q32.1 loss + age"); s0 = c0.summary.loc["loss_1q32"]
P(f"1q32.1 (age): HR={s0['exp(coef)']:.3f} ({s0['exp(coef) lower 95%']:.3f}–{s0['exp(coef) upper 95%']:.3f}) p={s0['p']:.4f}")
c = cox(z, ["loss_1q32", "age_z", "male"], "1q32.1 loss + age + sex")
s = c.summary.loc["loss_1q32"]; P(f"1q32.1 (age + sex): HR={s['exp(coef)']:.3f} ({s['exp(coef) lower 95%']:.3f}–{s['exp(coef) upper 95%']:.3f}) p={s['p']:.4f}")

pd.DataFrame(rows).to_csv(os.path.join(OUT, "cox_all_models_with_sex.tsv"), sep="\t", index=False)
open(os.path.join(OUT, "sex_adjusted_models_log.txt"), "w", encoding="utf-8").write("\n".join(LOG))
P("\n[OK] outputs in", OUT)
