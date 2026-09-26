"""Is BP_total still prognostic after removing artifact-prone breakpoints?

Filters: (A) 8p23.1 segmental-duplication blocks (REPD 7.0–8.5 Mb; REPP 12.0–13.0 Mb);
(B) breakpoints at identical coordinates shared by >= 50 patients (recurrent segmentation
boundaries typical of segmental duplications, germline CNVs or low mappability);
(C) homozygous deletions < 10 kb; (D) chromosomes X and Y; (E) B + C + D.
Models: log10(BP) + HRD + age + sex (N = 908), and a likelihood-ratio test for adding
log10(BP) to ISS + HRD + age + sex (N = 880). Outputs: outputs/post_pipeline/artifact_sensitivity/.
"""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from lifelines import CoxPHFitter
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config import PROC, HC_CLASSES, out_dir, load_clinical
warnings.filterwarnings("ignore")
OUT = out_dir("artifact_sensitivity")
s = pd.read_csv(PROC / "combined_cnvs_classified_adjusted.tsv", sep="\t", usecols=["Chromosome", "Start", "End", "Participant_ID", "CNV_Type_Ajustado"], dtype={"Chromosome": str})
s = s[s.CNV_Type_Ajustado.isin(HC_CLASSES)].copy()
s["small_homdel"] = s.CNV_Type_Ajustado.str.startswith("Homozygous") & ((s.End - s.Start) < 10_000)
bp = pd.concat([s[["Participant_ID", "Chromosome", "Start", "small_homdel"]].rename(columns={"Start": "pos"}),
                s[["Participant_ID", "Chromosome", "End", "small_homdel"]].rename(columns={"End": "pos"})], ignore_index=True)
bp["shared50"] = bp.groupby(["Chromosome", "pos"]).Participant_ID.transform("nunique") >= 50
bp["segdup8p"] = (bp.Chromosome == "8") & (((bp.pos >= 7_000_000) & (bp.pos < 8_500_000)) | ((bp.pos >= 12_000_000) & (bp.pos < 13_000_000)))
bp["sexchr"] = bp.Chromosome.isin(["X", "Y"])
filters = {"none": np.zeros(len(bp), bool), "A_no_8p23.1_segdup": bp.segdup8p.values, "B_no_shared_50plus": bp.shared50.values,
           "C_no_homdel_lt10kb": bp.small_homdel.values, "D_no_XY": bp.sexchr.values, "E_B+C+D": (bp.shared50 | bp.small_homdel | bp.sexchr).values}
d = load_clinical(); rows = []
for name, mask in filters.items():
    z = d.merge(bp[~mask].groupby("Participant_ID").size().rename("BPf"), left_on="Participant_ID", right_index=True, how="left")
    z["BPf"] = z.BPf.fillna(0); z["l"] = np.log10(z.BPf.clip(lower=1)); z["l"] = (z.l - z.l.mean()) / z.l.std()
    r = CoxPHFitter().fit(z[["time", "event", "l", "HRD", "age_z", "male"]], "time", "event").summary.loc["l"]
    e = z.dropna(subset=["ISS"])
    f0 = CoxPHFitter().fit(e[["time", "event", "ISS", "HRD", "age_z", "male"]], "time", "event")
    f1 = CoxPHFitter().fit(e[["time", "event", "ISS", "HRD", "age_z", "male", "l"]], "time", "event")
    rows.append(dict(filter=name, breakpoints_removed_pct=round(100 * mask.mean(), 1),
                     corr_with_original=round(np.corrcoef(np.log10(z.BPf.clip(lower=1)), np.log10(z.BP_total))[0, 1], 3),
                     HR=round(r["exp(coef)"], 3), CI95_low=round(r["exp(coef) lower 95%"], 3), CI95_high=round(r["exp(coef) upper 95%"], 3), p=round(r["p"], 4),
                     LRT_p_over_ISS_HRD_age_sex=round(stats.chi2.sf(2 * (f1.log_likelihood_ - f0.log_likelihood_), 1), 4)))
t = pd.DataFrame(rows); print(t.to_string(index=False)); t.to_csv(OUT / "bp_total_artifact_filters.tsv", sep="\t", index=False)
