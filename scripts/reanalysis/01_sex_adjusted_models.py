"""Survival models with sex actually included as a covariate.

In the V17 notebook run, the `sex` column did not reach the models of the HRD,
non-linearity and sensitivity sections (the clinical table there only carried
`demographic.gender`), so models labelled "adjusted for age and sex" were adjusted
for age only. This script refits those models from the V17 outputs without changing
any input. Outputs: outputs/post_pipeline/sex_adjusted_models/.
"""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config import PROC, HC_CLASSES, out_dir, load_clinical, iss_subset
warnings.filterwarnings("ignore")
OUT = out_dir("sex_adjusted_models")
LOG, ROWS = [], []
def log(*a):
    s = " ".join(map(str, a)); LOG.append(s); print(s, flush=True)
def cox(df, cols, label):
    x = df[["time", "event"] + cols].dropna()
    c = CoxPHFitter().fit(x, "time", "event")
    for v in cols:
        s = c.summary.loc[v]
        ROWS.append(dict(analysis=label, variable=v, N=len(x), events=int(x.event.sum()), HR=s["exp(coef)"],
                         CI95_low=s["exp(coef) lower 95%"], CI95_high=s["exp(coef) upper 95%"], p=s["p"],
                         C_index=c.concordance_index_, logLik=c.log_likelihood_, n_params=len(cols)))
    return c
def hr(c, v): s = c.summary.loc[v]; return f"HR={s['exp(coef)']:.3f} ({s['exp(coef) lower 95%']:.3f}–{s['exp(coef) upper 95%']:.3f}) p={s['p']:.4f}"

d = load_clinical()
log(f"Cohort: N={len(d)}, events={int(d.event.sum())}, male={d.male.sum()}, female={(1 - d.male).sum()}")
d["Q"] = pd.qcut(d.BP_total, 4, labels=False) + 1

log("\n## 1. BP_total in the full cohort (N = 908)")
for cols, lab in [(["log10_BP_std"], "log10BP univariate"), (["log10_BP_std", "HRD", "age_z", "male"], "log10BP + HRD + age + sex"),
                  (["BP_high"], "BP>1128 univariate"), (["BP_high", "HRD", "age_z", "male"], "BP>1128 + HRD + age + sex"),
                  (["Q", "HRD", "age_z", "male"], "ordinal quartile + HRD + age + sex"), (["BP_high", "HRD", "age_z"], "BP>1128 + HRD + age (as run in V17)")]:
    c = cox(d, cols, lab); log(f"{lab:40s} {hr(c, cols[0])} C={c.concordance_index_:.4f}")
for inter, lab in [("HRD", "BP_total x HRD"), ("male", "BP_total x sex")]:
    x = d.copy(); x["inter"] = x.log10_BP_std * x[inter]
    c = cox(x, ["log10_BP_std", inter, "inter", "age_z"] + ([] if inter == "male" else ["male"]), f"interaction {lab}")
    log(f"interaction {lab}: p={c.summary.loc['inter', 'p']:.3f}")
for sx in ["male", "female"]:
    x = d[d.sex == sx]; c = cox(x, ["BP_high", "HRD", "age_z"], f"BP>1128 + HRD + age, {sx} only")
    log(f"{sx:6s} only (N={len(x)}): BP>1128 {hr(c, 'BP_high')}")

log("\n## 2. Nested models with ISS")
e = iss_subset(d)
M = {"M1_ISS": ["ISS"], "M2_BPhigh": ["BP_high"], "M3_log10BP": ["log10_BP_std"], "M4_ISS_BPhigh": ["ISS", "BP_high"],
     "M5_ISS_BPhigh_HRD_age_sex": ["ISS", "BP_high", "HRD", "age_z", "male"], "ref_ISS_age_sex": ["ISS", "age_z", "male"],
     "ref_ISS_HRD_age_sex": ["ISS", "HRD", "age_z", "male"], "M5b_ISS_log10BP_HRD_age_sex": ["ISS", "log10_BP_std", "HRD", "age_z", "male"]}
F = {k: cox(e, v, k) for k, v in M.items()}
for k, c in F.items(): log(f"{k:30s} C={c.concordance_index_:.4f} logLik={c.log_likelihood_:.3f}")
lrt = []
for a, b in [("M4_ISS_BPhigh", "M1_ISS"), ("M5_ISS_BPhigh_HRD_age_sex", "M1_ISS"), ("M5_ISS_BPhigh_HRD_age_sex", "ref_ISS_age_sex"),
             ("M5_ISS_BPhigh_HRD_age_sex", "ref_ISS_HRD_age_sex"), ("M5b_ISS_log10BP_HRD_age_sex", "ref_ISS_HRD_age_sex")]:
    df_ = len(M[a]) - len(M[b]); chi = 2 * (F[a].log_likelihood_ - F[b].log_likelihood_); p = stats.chi2.sf(chi, df_)
    lrt.append(dict(model=a, versus=b, chi2=chi, df=df_, p=p, C_model=F[a].concordance_index_, C_ref=F[b].concordance_index_))
    log(f"LRT {a} vs {b}: chi2={chi:.2f}, df={df_}, p={p:.4g}")
pd.DataFrame(lrt).to_csv(OUT / "lrt_iss_models.tsv", sep="\t", index=False)

log("\n## 3. Classification-threshold sensitivity (BP_total recomputed per scheme)")
SC = {"Chaves_2026": (-1.5, -0.5, -0.2, 0.2, 0.5, 1.0), "Skerget_2024": (-2.32, -0.1613, -0.1613, 0.1613, 0.1613, 2.32),
      "Talevich_2016": (-1.1, -0.25, -0.25, 0.2, 0.2, 0.7)}
seg = pd.read_csv(PROC / "combined_cnvs_classified_adjusted.tsv", sep="\t", usecols=["Participant_ID", "Segment_Mean"])
x = seg.Segment_Mean.values
for name, (hd, l1, n0, n1, g1, amp) in SC.items():
    neutral = (x >= n0) & (x <= n1)
    keep = ((x <= hd) | (x < l1) | (x >= amp) | (x > g1)) & ~neutral & ~np.isnan(x)
    z = d.merge(seg[keep].groupby("Participant_ID").size().mul(2).rename("BP_s"), left_on="Participant_ID", right_index=True, how="left")
    z["ls"] = np.log10(z.BP_s.clip(lower=1)); z["ls"] = (z.ls - z.ls.mean()) / z.ls.std()
    hi = z.BP_s > z.BP_s.median()
    p_lr = logrank_test(z.time[hi], z.time[~hi], z.event[hi], z.event[~hi]).p_value
    c = cox(z, ["ls", "HRD", "age_z", "male"], f"sensitivity {name}: log10BP + HRD + age + sex")
    log(f"{name:14s} log-rank (median split) p={p_lr:.4f}; adjusted Cox {hr(c, 'ls')}")

log("\n## 4. 1q32.1 loss adjusted for age and sex")
s1 = pd.read_csv(PROC / "combined_cnvs_classified_adjusted.tsv", sep="\t", usecols=["Chromosome", "Start", "End", "Participant_ID", "CNV_Type_Ajustado"], dtype={"Chromosome": str})
car = set(s1[(s1.Chromosome == "1") & (s1.Start == 206155001) & (s1.End == 206387000) & (s1.CNV_Type_Ajustado == "Loss (1 copy)")].Participant_ID)
z = d.copy(); z["loss_1q32"] = z.Participant_ID.isin(car).astype(int)
log(f"carriers: {z.loss_1q32.sum()}/{len(z)}")
log("age:       " + hr(cox(z, ["loss_1q32", "age_z"], "1q32.1 + age"), "loss_1q32"))
log("age + sex: " + hr(cox(z, ["loss_1q32", "age_z", "male"], "1q32.1 + age + sex"), "loss_1q32"))

pd.DataFrame(ROWS).to_csv(OUT / "cox_all_models_with_sex.tsv", sep="\t", index=False)
(OUT / "log.txt").write_text("\n".join(LOG), encoding="utf-8")
print("\n[OK]", OUT)
