"""Paths shared by the post-pipeline scripts.

By default the scripts expect the notebook outputs of the published run under
outputs/run_20260123_154712/{results,processed} inside the repository. Point them
elsewhere with environment variables:

    COMMPASS_RESULTS    folder with the notebook `results/` outputs
    COMMPASS_PROCESSED  folder with the notebook `processed/` outputs
    COMMPASS_OUT        folder where post-pipeline outputs are written
"""
import os
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
_RUN = REPO / "outputs" / "run_20260123_154712"
RES = Path(os.environ.get("COMMPASS_RESULTS", _RUN / "results"))
PROC = Path(os.environ.get("COMMPASS_PROCESSED", _RUN / "processed"))
OUT = Path(os.environ.get("COMMPASS_OUT", REPO / "outputs" / "post_pipeline"))

HC_CLASSES = ["Loss (1 copy)", "Homozygous deletion (0 copies)",
              "Gain (3 copies)", "High-level amplification (≥4 copies)"]


def out_dir(name: str) -> Path:
    p = OUT / name
    p.mkdir(parents=True, exist_ok=True)
    return p


def load_clinical():
    """908 patients with breakpoint metrics + HRD + ISS, with model covariates."""
    import numpy as np
    import pandas as pd
    sf = pd.read_csv(RES / "survival_features_merged.tsv", sep="\t")
    sf = sf[sf.BP_total.notna()]
    hrd = pd.read_csv(RES / "hrd" / "hrd_classification.tsv", sep="\t")[["Participant_ID", "HRD_status"]]
    iss = pd.read_csv(RES / "os_df_patient_level.tsv", sep="\t", low_memory=False)[["Participant_ID", "diagnoses.iss_stage"]]
    d = sf.merge(hrd, on="Participant_ID").merge(iss, on="Participant_ID")
    d["HRD"] = (d.HRD_status == "HRD").astype(int)
    d["male"] = (d.sex == "male").astype(int)
    d["ISS"] = d["diagnoses.iss_stage"].map({"I": 1, "II": 2, "III": 3})
    d["log10_BP"] = np.log10(d.BP_total.clip(lower=1))
    d["log10_BP_std"] = (d.log10_BP - d.log10_BP.mean()) / d.log10_BP.std()
    d["BP_high"] = (d.BP_total > 1128).astype(int)
    d["age_z"] = (d.age - d.age.mean()) / d.age.std()
    return d


def iss_subset(d):
    """Patients with valid ISS (I–III); age re-standardized within the subset."""
    e = d.dropna(subset=["ISS"]).copy()
    e["age_z"] = (e.age - e.age.mean()) / e.age.std()
    return e
