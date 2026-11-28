#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
test_1q32_artifact.py
=====================

Tests A0-A4 for the 1q32.1 "protective loss" signal (CNV-MMRF-COMMPASS-PIPELINE, V17; rerun on V18).

Manuscript item: 1q32.1 results (segmental duplication, mirror of 1q gain). Also writes patient_features_1q.tsv,
used by gain1q_unique_sequence.py and tables/tableS9_ph_diagnostics.py.

Question: is the monoallelic loss at chr1:206,155,001-206,387,000 (hg38) a real
somatic event, or a by-product of the SRGAP2/FAM72 segmental duplication
(99.4% identity with 1q21.1 and 1p12) and/or a mirror of 1q gain?

    A0  Benjamini-Hochberg family of the top-10 segments, with and without
        sex-chromosome segments.
    A1  log2 inside the duplication versus the flanking unique sequence.
    A2  1q32.1 loss x 1q gain: 2x2 table, Fisher exact test, Kaplan-Meier.
    A3  Cox models for the loss with and without adjustment for 1q gain.
    A4  Spearman correlation between the interval and its paralogous blocks.

Nothing is imputed. Covariates that cannot be found are reported and skipped.
Every table is written to disk so numbers can be checked against the pipeline.

Usage (PowerShell):
    python .\\test_1q32_artifact.py --results-dir "X:\\path\\to\\results" `
        --segments "X:\\path\\to\\unfiltered_segments.txt"

IMPORTANT: A1-A4 need the UNFILTERED segment table (all copy states, i.e. the
1,159,894-segment table). The high-confidence table drops neutral and
"Indeterminado" segments, so single-copy gains (log2 ~0.41 at 65-70% purity)
are absent from it and 1q gain cannot be called. The script detects a filtered
table and says so in the summary.

Requires: pandas, numpy, scipy, lifelines, matplotlib.
"""

import argparse
import datetime as dt
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

# --------------------------------------------------------------------------
# CONFIG - edit here (in VSCode) if the defaults do not match your files
# --------------------------------------------------------------------------
DEFAULT_RESULTS_DIR = r"."          # folder holding the pipeline TSV outputs
SEGMENTS_FILE = "combined_cnvs_filtrado_somatica.txt"
CLINICAL_FILE = "os_df_patient_level.tsv"
HRD_FILE = "hrd_classification.tsv"
TOP10_FILE = "top10_recurrent_segments_cox_table.tsv"

# hg38 coordinates (UCSC cytoBand and genomicSuperDups, checked 2026-11-09)
REGIONS = {
    # the 232 kb segment reported in the manuscript
    "seg_1q32": ("1", 206_155_001, 206_387_000),
    # unique sequence just outside the duplication (dup spans 206,151,619-206,409,977)
    "flank_prox": ("1", 205_800_000, 206_140_000),
    "flank_dist": ("1", 206_420_000, 206_700_000),
    # paralogous blocks of the same duplication
    "paralog_1q21": ("1", 143_920_403, 145_129_140),
    "paralog_1p12": ("1", 121_132_761, 121_391_237),
    # unique 1q used to call 1q gain: 1q21.3 and 1q23-1q31
    "arm_1q21_3": ("1", 150_600_000, 155_100_000),
    "arm_1q23_q31": ("1", 156_600_000, 198_700_000),
}

LOSS_MAX = -0.5        # monoallelic loss: -1.5 < log2 <= -0.5 (manuscript scheme)
HOMDEL_MAX = -1.5      # homozygous deletion: log2 <= -1.5
GAIN_1Q_MIN = 0.30     # arm-level gain, same cut-off the manuscript uses for HRD
GAIN_SENSITIVITY = [0.1613, 0.30, 0.50]   # Skerget / HRD-like / primary scheme
MIN_COVERAGE = 0.50    # min fraction of a region covered by segments (unfiltered table)

# column-name candidates (first match wins, case-insensitive)
COLS = {
    "patient": ["Participant_ID", "participant_id", "patient_id", "Patient_ID",
                "case_id", "submitter_id", "PUBLIC_ID", "public_id"],
    "chrom": ["Chromosome", "chromosome", "chrom", "chr"],
    "start": ["Start", "start", "Start_Position"],
    "end": ["End", "end", "End_Position"],
    "log2": ["Segment_Mean", "segment_mean", "log2", "log2_ratio"],
    "time": ["OS_time", "os_time", "time", "duration", "OS_days", "os_days",
             "days", "T", "survival_time", "days_to_event"],
    "event": ["OS_status", "os_status", "event", "status", "E", "death",
              "vital_status", "OS_event"],
    "age": ["age", "Age", "age_at_diagnosis", "age_at_index", "idade"],
    "sex": ["sex", "Sex", "gender", "Gender", "sexo", "demographic.gender"],
    "iss": ["ISS", "iss", "iss_stage", "ISS_stage", "diagnoses.iss_stage"],
    "bp": ["BP_total", "bp_total"],
    "hrd": ["HRD", "hrd", "HRD_status", "hrd_status", "is_HRD", "HRD_IMWG",
            "hyperdiploid"],
    "pval": ["p", "p_value", "pval", "P", "p-value", "pvalue", "p_cox"],
    "segid": ["SegmentID_exact", "segment_id", "SegmentID", "segment", "locus",
              "Segment"],
}

# Portuguese-coded sex labels must stay as they are: they match the clinical data
MALE = {"male", "m", "masculino", "homem", "1"}
FEMALE = {"female", "f", "feminino", "mulher", "0"}


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------
class Log:
    """Collects the summary lines and echoes them to the console."""

    def __init__(self):
        self.lines = []

    def __call__(self, text=""):
        print(text)
        self.lines.append(str(text))

    def save(self, path):
        with open(path, "w", encoding="utf-8") as fh:
            fh.write("\n".join(self.lines) + "\n")


def find_col(df, key, required=True):
    """Return the first column of df that matches the candidates for key."""
    lower = {c.lower(): c for c in df.columns}
    for cand in COLS[key]:
        if cand.lower() in lower:
            return lower[cand.lower()]
    if required:
        raise KeyError(
            f"No column for '{key}'. Tried {COLS[key]}. "
            f"Columns available: {list(df.columns)}"
        )
    return None


def read_table(path):
    """Read a delimited text file (tab if the header has tabs, else sniff)."""
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        header = fh.readline()
    if "\t" in header:
        return pd.read_csv(path, sep="\t", low_memory=False)
    return pd.read_csv(path, sep=None, engine="python")


def bh_adjust(pvals):
    """Benjamini-Hochberg q-values (NaN-safe)."""
    p = np.asarray(pvals, dtype=float)
    q = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    m = ok.sum()
    if m == 0:
        return q
    order = np.argsort(p[ok])
    ranked = p[ok][order] * m / np.arange(1, m + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(m)
    out[order] = np.minimum(ranked, 1.0)
    q[ok] = out
    return q


def region_stats(seg, region, filtered):
    """
    Length-weighted mean log2 per patient over a region.

    Unfiltered table: mean over the covered part; patients with coverage below
    MIN_COVERAGE get NaN. Filtered table: uncovered bases are neutral or
    indeterminate segments that were dropped, so they count as log2 = 0.
    """
    chrom, start, end = region
    length = end - start + 1
    sub = seg[(seg["chrom"] == chrom) & (seg["end"] >= start) & (seg["start"] <= end)].copy()
    if sub.empty:
        return pd.DataFrame(columns=["mean", "cov"])
    ov = (np.minimum(sub["end"], end) - np.maximum(sub["start"], start) + 1).clip(lower=0)
    sub["ov"] = ov
    sub["w"] = ov * sub["log2"]
    agg = sub.groupby("patient").agg(ov=("ov", "sum"), w=("w", "sum"))
    cov = (agg["ov"] / length).clip(upper=1.0)
    if filtered:
        mean = agg["w"] / np.maximum(agg["ov"], length)
    else:
        mean = agg["w"] / agg["ov"]
        mean[cov < MIN_COVERAGE] = np.nan
    return pd.DataFrame({"mean": mean, "cov": cov})


def encode_sex(series):
    s = series.astype(str).str.strip().str.lower()
    out = pd.Series(np.nan, index=series.index, dtype=float)
    out[s.isin(MALE)] = 1.0
    out[s.isin(FEMALE)] = 0.0
    return out


def encode_iss(series):
    s = series.astype(str).str.upper().str.replace("STAGE", "", regex=False).str.strip()
    mapping = {"I": 1, "II": 2, "III": 3, "1": 1, "2": 2, "3": 3,
               "1.0": 1, "2.0": 2, "3.0": 3}
    return s.map(mapping).astype(float)


def encode_event(series):
    if pd.api.types.is_numeric_dtype(series):
        return series.astype(float)
    s = series.astype(str).str.strip().str.lower()
    dead = {"dead", "deceased", "1", "true", "event", "obito", "óbito"}
    alive = {"alive", "living", "0", "false", "censored", "vivo"}
    out = pd.Series(np.nan, index=series.index, dtype=float)
    out[s.isin(dead)] = 1.0
    out[s.isin(alive)] = 0.0
    return out


def encode_binary(series):
    if pd.api.types.is_numeric_dtype(series):
        return series.astype(float)
    s = series.astype(str).str.strip().str.lower()
    yes = {"hrd", "true", "yes", "sim", "1", "hyperdiploid", "hiperdiploide"}
    no = {"non-hrd", "nhrd", "false", "no", "nao", "não", "0", "non-hyperdiploid",
          "nao hiperdiploide", "não hiperdiploide", "nonhrd"}
    out = pd.Series(np.nan, index=series.index, dtype=float)
    out[s.isin(yes)] = 1.0
    out[s.isin(no)] = 0.0
    return out


def fit_cox(df, covars, log, label):
    """Fit a Cox model and return one row per covariate."""
    from lifelines import CoxPHFitter

    d = df[["time", "event"] + covars].dropna()
    rows = []
    if d["event"].sum() < 10 or d[covars].nunique().min() < 2:
        log(f"  {label}: skipped (events={int(d['event'].sum())}, a covariate is constant)")
        return rows
    cph = CoxPHFitter()
    cph.fit(d, duration_col="time", event_col="event")
    s = cph.summary
    for cov in covars:
        rows.append({
            "model": label, "covariate": cov, "n": len(d),
            "events": int(d["event"].sum()),
            "HR": s.loc[cov, "exp(coef)"],
            "CI95_low": s.loc[cov, "exp(coef) lower 95%"],
            "CI95_high": s.loc[cov, "exp(coef) upper 95%"],
            "p": s.loc[cov, "p"],
        })
    r = [x for x in rows if x["covariate"] == "loss_1q32"]
    if r:
        r = r[0]
        log(f"  {label}: loss_1q32 HR={r['HR']:.2f} "
            f"(95% CI {r['CI95_low']:.2f}-{r['CI95_high']:.2f}), p={r['p']:.4f}, "
            f"n={r['n']}, events={r['events']}")
    return rows


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results-dir", default=DEFAULT_RESULTS_DIR)
    ap.add_argument("--segments", default=None,
                    help="segment table (default: RESULTS_DIR/%s)" % SEGMENTS_FILE)
    ap.add_argument("--clinical", default=None)
    ap.add_argument("--hrd", default=None)
    ap.add_argument("--top10", default=None)
    ap.add_argument("--out-dir", default=None)
    args = ap.parse_args()

    try:
        import lifelines  # noqa: F401
    except ImportError:
        sys.exit("lifelines is required for the survival models. "
                 "Install it in the pipeline virtual environment: pip install lifelines")

    rd = args.results_dir
    p_seg = args.segments or os.path.join(rd, SEGMENTS_FILE)
    p_cli = args.clinical or os.path.join(rd, CLINICAL_FILE)
    p_hrd = args.hrd or os.path.join(rd, HRD_FILE)
    p_top = args.top10 or os.path.join(rd, TOP10_FILE)
    stamp = dt.datetime.now().strftime("%Y%m%d_%H%M")
    out = args.out_dir or os.path.join(rd, f"tests_1q32_{stamp}")
    os.makedirs(out, exist_ok=True)

    log = Log()
    log("1q32.1 artifact tests (A0-A4)")
    log(f"run: {stamp}")
    log(f"segments: {p_seg}")
    log(f"clinical: {p_cli}")
    log(f"output:   {out}")
    log()

    # ---------------- A0: BH family of the top-10 segments ----------------
    log("== A0. Benjamini-Hochberg family of the top-10 segments ==")
    if os.path.exists(p_top):
        top = read_table(p_top)
        pcol = find_col(top, "pval", required=False)
        scol = find_col(top, "segid", required=False)
        if pcol is None:
            log(f"  no p-value column found. Columns: {list(top.columns)}")
        else:
            top["q_BH_all"] = bh_adjust(top[pcol])
            if scol is not None:
                sid = top[scol].astype(str).str.lower().str.replace("chr", "", regex=False)
                is_sex = sid.str.match(r"^\s*(x|y)\b|^\s*(x|y)[:_\-]")
            else:
                is_sex = top.apply(
                    lambda r: any(str(v).strip().lower() in {"y", "chry", "x", "chrx"}
                                  for v in r.values), axis=1)
            top["sex_chrom"] = is_sex
            top["q_BH_autosomes"] = np.nan
            top.loc[~is_sex, "q_BH_autosomes"] = bh_adjust(top.loc[~is_sex, pcol])
            top.to_csv(os.path.join(out, "A0_top10_bh.tsv"), sep="\t", index=False)
            show = [c for c in [scol, pcol, "q_BH_all", "sex_chrom", "q_BH_autosomes"] if c]
            log(top.sort_values(pcol)[show].to_string(index=False))
            log(f"  segments on sex chromosomes in the family: {int(is_sex.sum())}")
    else:
        log(f"  file not found: {p_top} (skipped)")
    log()

    # ---------------- load segments ----------------
    if not os.path.exists(p_seg):
        log(f"FATAL: segment table not found: {p_seg}")
        log.save(os.path.join(out, "summary.txt"))
        sys.exit(1)
    raw = read_table(p_seg)
    seg = pd.DataFrame({
        "patient": raw[find_col(raw, "patient")].astype(str),
        "chrom": raw[find_col(raw, "chrom")].astype(str)
                 .str.replace("chr", "", regex=False).str.strip(),
        "start": pd.to_numeric(raw[find_col(raw, "start")], errors="coerce"),
        "end": pd.to_numeric(raw[find_col(raw, "end")], errors="coerce"),
        "log2": pd.to_numeric(raw[find_col(raw, "log2")], errors="coerce"),
    }).dropna()
    n_pat = seg["patient"].nunique()
    frac_neutral = (seg["log2"].abs() < 0.2).mean()
    filtered = frac_neutral < 0.02
    log("== Segment table ==")
    log(f"  segments: {len(seg):,}   patients: {n_pat}")
    log(f"  fraction with |log2| < 0.2: {frac_neutral:.3f}")
    if filtered:
        log("  WARNING: this looks like the high-confidence (filtered) table.")
        log("  Neutral and indeterminate segments are missing, so single-copy 1q gains")
        log("  cannot be called. A1-A4 below are NOT valid for the manuscript until")
        log("  the script is re-run with --segments pointing to the unfiltered table.")
    log()
    # BP_total as defined in the manuscript: two edges per high-confidence segment
    # (log2 <= -0.5 or log2 > 0.5). Only meaningful on the unfiltered table.
    hc = seg[(seg["log2"] <= LOSS_MAX) | (seg["log2"] > 0.5)]
    bp_from_segments = 2 * hc.groupby("patient").size()
    log(f"  BP_total recomputed from segments: median {bp_from_segments.median():.0f}, "
        f"range {bp_from_segments.min()}-{bp_from_segments.max()}   "
        f"[manuscript: median 976, range 332-33,366]")
    log()
    seg = seg[seg["chrom"] == "1"]
    patients = pd.Index(sorted(raw[find_col(raw, "patient")].astype(str).unique()),
                        name="patient")

    # ---------------- per-patient region means ----------------
    feat = pd.DataFrame(index=patients)
    for name, region in REGIONS.items():
        rs = region_stats(seg, region, filtered)
        feat[f"log2_{name}"] = pd.to_numeric(rs["mean"].reindex(patients), errors="coerce")
        feat[f"cov_{name}"] = pd.to_numeric(rs["cov"].reindex(patients),
                                            errors="coerce").fillna(0.0)
        if filtered:
            feat[f"log2_{name}"] = feat[f"log2_{name}"].fillna(0.0)

    # exact-segment loss call, as in the manuscript (same two coordinates)
    _, s0, e0 = REGIONS["seg_1q32"]
    exact = seg[(seg["start"].sub(s0).abs() <= 1) & (seg["end"].sub(e0).abs() <= 1)]
    exact_loss = exact[(exact["log2"] <= LOSS_MAX) & (exact["log2"] > HOMDEL_MAX)]
    feat["loss_1q32_exact"] = feat.index.isin(exact_loss["patient"]).astype(float)
    feat["log2_exact_segment"] = exact.groupby("patient")["log2"].mean().reindex(patients)
    # region-mean loss call (does not depend on identical breakpoints)
    feat["loss_1q32_region"] = (feat["log2_seg_1q32"] <= LOSS_MAX).astype(float)
    feat.loc[feat["log2_seg_1q32"].isna(), "loss_1q32_region"] = np.nan

    # 1q gain from unique sequence (length-weighted over the two unique blocks)
    l1 = REGIONS["arm_1q21_3"][2] - REGIONS["arm_1q21_3"][1]
    l2 = REGIONS["arm_1q23_q31"][2] - REGIONS["arm_1q23_q31"][1]
    a, b = feat["log2_arm_1q21_3"], feat["log2_arm_1q23_q31"]
    feat["log2_1q_unique"] = np.where(a.notna() & b.notna(), (a * l1 + b * l2) / (l1 + l2),
                                      np.where(a.notna(), a, b))
    for thr in GAIN_SENSITIVITY:
        col = f"gain1q_{thr}"
        feat[col] = (feat["log2_1q_unique"] >= thr).astype(float)
        feat.loc[feat["log2_1q_unique"].isna(), col] = np.nan
    feat["gain1q"] = feat[f"gain1q_{GAIN_1Q_MIN}"]
    feat["gain1q21_3"] = (feat["log2_arm_1q21_3"] >= GAIN_1Q_MIN).astype(float)
    feat.loc[feat["log2_arm_1q21_3"].isna(), "gain1q21_3"] = np.nan

    n_exact = int(feat["loss_1q32_exact"].sum())
    log("== Loss calls at 1q32.1 ==")
    log(f"  exact segment (same coordinates, -1.5 < log2 <= -0.5): {n_exact}/{n_pat} "
        f"({100 * n_exact / n_pat:.1f}%)   [manuscript: 522/908 = 57.5%]")
    log(f"  patients with the exact segment at any copy state: {exact['patient'].nunique()}")
    log(f"  region mean <= {LOSS_MAX}: {int(feat['loss_1q32_region'].sum())}/{n_pat}")
    log()
    feat["loss_1q32"] = feat["loss_1q32_exact"]

    # ---------------- A1: inside versus outside the duplication ----------------
    log("== A1. log2 inside the duplication versus flanking unique sequence ==")
    car = feat[feat["loss_1q32"] == 1]
    non = feat[feat["loss_1q32"] == 0]
    rows = []
    for name in ["seg_1q32", "flank_prox", "flank_dist", "paralog_1q21",
                 "paralog_1p12", "arm_1q21_3", "arm_1q23_q31"]:
        c, n_ = car[f"log2_{name}"].dropna(), non[f"log2_{name}"].dropna()
        rows.append({
            "region": name,
            "carriers_n": len(c), "carriers_median": c.median(),
            "carriers_q25": c.quantile(0.25), "carriers_q75": c.quantile(0.75),
            "noncarriers_n": len(n_), "noncarriers_median": n_.median(),
            "MannWhitney_p": stats.mannwhitneyu(c, n_).pvalue if len(c) and len(n_) else np.nan,
        })
    a1 = pd.DataFrame(rows)
    a1.to_csv(os.path.join(out, "A1_log2_inside_vs_flanks.tsv"), sep="\t", index=False)
    log(a1.round(3).to_string(index=False))
    both = car[["log2_flank_prox", "log2_flank_dist"]].dropna()
    if len(both):
        ext = ((both["log2_flank_prox"] <= -0.3) | (both["log2_flank_dist"] <= -0.3)).sum()
        log(f"  carriers whose loss extends into a unique flank (log2 <= -0.3): "
            f"{int(ext)}/{len(both)} ({100 * ext / len(both):.1f}%)")
        log("  Reading: a real deletion usually extends past the duplication in a share of")
        log("  carriers. A loss confined to the duplication in nearly all carriers points")
        log("  to mapping or paralog copy number, not to a somatic deletion.")
    log()

    # ---------------- A2: loss x 1q gain ----------------
    log("== A2. 1q32.1 loss x 1q gain ==")
    a2_rows = []
    for col in [f"gain1q_{t}" for t in GAIN_SENSITIVITY] + ["gain1q21_3"]:
        d = feat[["loss_1q32", col]].dropna()
        tab = pd.crosstab(d["loss_1q32"], d[col]).reindex(index=[0.0, 1.0],
                                                           columns=[0.0, 1.0], fill_value=0)
        odds, p = stats.fisher_exact(tab.values)
        a2_rows.append({
            "gain_definition": col, "n": len(d),
            "noLoss_noGain": tab.loc[0.0, 0.0], "noLoss_gain": tab.loc[0.0, 1.0],
            "loss_noGain": tab.loc[1.0, 0.0], "loss_gain": tab.loc[1.0, 1.0],
            "pct_gain_in_noLoss": 100 * tab.loc[0.0, 1.0] / max(tab.loc[0.0].sum(), 1),
            "pct_gain_in_loss": 100 * tab.loc[1.0, 1.0] / max(tab.loc[1.0].sum(), 1),
            "odds_ratio": odds, "fisher_p": p,
        })
    a2 = pd.DataFrame(a2_rows)
    a2.to_csv(os.path.join(out, "A2_loss_x_gain1q.tsv"), sep="\t", index=False)
    log(a2.round(4).to_string(index=False))
    log(f"  main definition: mean log2 over unique 1q >= {GAIN_1Q_MIN}")
    log()

    # ---------------- A4: paralog correlation ----------------
    log("== A4. Spearman correlation with the 1q32.1 interval ==")
    a4_rows = []
    x_name = "log2_exact_segment" if feat["log2_exact_segment"].notna().sum() > 30 \
        else "log2_seg_1q32"
    for name in ["paralog_1q21", "paralog_1p12", "flank_dist", "flank_prox",
                 "arm_1q21_3", "arm_1q23_q31"]:
        d = feat[[x_name, f"log2_{name}"]].dropna()
        if len(d) > 10 and d.nunique().min() > 1:
            rho, p = stats.spearmanr(d.iloc[:, 0], d.iloc[:, 1])
            a4_rows.append({"x": x_name, "y": name, "n": len(d), "rho": rho, "p": p})
    a4 = pd.DataFrame(a4_rows)
    a4.to_csv(os.path.join(out, "A4_spearman.tsv"), sep="\t", index=False)
    log(a4.round(4).to_string(index=False) if len(a4) else "  not enough data")
    log()

    feat.to_csv(os.path.join(out, "patient_features_1q.tsv"), sep="\t")

    # ---------------- clinical data ----------------
    if not os.path.exists(p_cli):
        log(f"clinical table not found: {p_cli} -> A2 survival and A3 skipped")
        log.save(os.path.join(out, "summary.txt"))
        return
    cli = read_table(p_cli)
    c_pat = find_col(cli, "patient")
    d = pd.DataFrame({"patient": cli[c_pat].astype(str)})
    d["time"] = pd.to_numeric(cli[find_col(cli, "time")], errors="coerce")
    d["event"] = encode_event(cli[find_col(cli, "event")])
    found = {}
    for key, enc in [("age", lambda s: pd.to_numeric(s, errors="coerce")),
                     ("sex", encode_sex), ("iss", encode_iss),
                     ("bp", lambda s: pd.to_numeric(s, errors="coerce"))]:
        col = find_col(cli, key, required=False)
        found[key] = col
        if col is not None:
            d[key] = enc(cli[col])
    if "bp" not in d or not d["bp"].notna().any():
        d["bp"] = d["patient"].map(bp_from_segments)
        found["bp"] = "recomputed from segments (2 x high-confidence segments)"
    d["log10_bp"] = np.log10(d["bp"].where(d["bp"] > 0))
    c_hrd = find_col(cli, "hrd", required=False)
    if c_hrd is not None:
        d["hrd"] = encode_binary(cli[c_hrd])
        found["hrd"] = c_hrd
    elif os.path.exists(p_hrd):
        h = read_table(p_hrd)
        hp, hc = find_col(h, "patient", required=False), find_col(h, "hrd", required=False)
        if hp and hc:
            hh = pd.DataFrame({"patient": h[hp].astype(str), "hrd": encode_binary(h[hc])})
            d = d.merge(hh.drop_duplicates("patient"), on="patient", how="left")
            found["hrd"] = f"{HRD_FILE}:{hc}"
    d = d.drop_duplicates("patient").merge(feat.reset_index(), on="patient", how="inner")
    d = d[d["time"].notna() & d["event"].notna() & (d["time"] > 0)]
    log("== Clinical data ==")
    log(f"  columns used: {found}")
    log(f"  patients with survival and segments: {len(d)}   deaths: {int(d['event'].sum())}")
    for k in ["age", "sex", "iss", "hrd", "log10_bp"]:
        if k in d:
            log(f"  {k}: non-missing {int(d[k].notna().sum())}")
        else:
            log(f"  {k}: NOT FOUND, left out of the models")
    log()

    # ---------------- A2 (survival): four groups ----------------
    log("== A2. Survival in the four loss x gain groups ==")
    g = d.dropna(subset=["loss_1q32", "gain1q"]).copy()
    g["group"] = np.select(
        [(g["loss_1q32"] == 1) & (g["gain1q"] == 0), (g["loss_1q32"] == 1) & (g["gain1q"] == 1),
         (g["loss_1q32"] == 0) & (g["gain1q"] == 0), (g["loss_1q32"] == 0) & (g["gain1q"] == 1)],
        ["loss / no gain", "loss / gain", "no loss / no gain", "no loss / gain"], default="NA")
    grp = g.groupby("group").agg(n=("event", "size"), deaths=("event", "sum"))
    grp["death_pct"] = 100 * grp["deaths"] / grp["n"]
    grp.to_csv(os.path.join(out, "A2_groups_survival.tsv"), sep="\t")
    log(grp.round(1).to_string())
    try:
        from lifelines import KaplanMeierFitter
        from lifelines.statistics import multivariate_logrank_test
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        if g["group"].nunique() > 1:
            lr = multivariate_logrank_test(g["time"], g["group"], g["event"])
            log(f"  log-rank across groups: p={lr.p_value:.4f}")
        fig, ax = plt.subplots(figsize=(7, 5))
        for name, sub in g.groupby("group"):
            if len(sub) >= 5:
                KaplanMeierFitter().fit(sub["time"], sub["event"],
                                        label=f"{name} (n={len(sub)})").plot_survival_function(
                    ax=ax, ci_show=False)
        ax.set_xlabel("Time (same unit as the clinical table)")
        ax.set_ylabel("Overall survival")
        ax.set_title("1q32.1 loss x 1q gain")
        fig.tight_layout()
        fig.savefig(os.path.join(out, "A2_km_loss_x_gain.png"), dpi=200)
        plt.close(fig)
    except Exception as exc:  # plotting must never hide the tables
        log(f"  Kaplan-Meier plot skipped: {exc}")
    log()

    # ---------------- A3: Cox models ----------------
    log("== A3. Cox models for the 1q32.1 loss ==")
    have = [k for k in ["age", "sex", "iss", "hrd", "log10_bp"] if k in d and d[k].notna().sum() > 50]
    for k in ["age", "log10_bp"]:
        if k in have:
            d[k] = (d[k] - d[k].mean()) / d[k].std()
    res = []
    base = [c for c in ["age"] if c in have]
    res += fit_cox(d, ["loss_1q32"] + base, log, "M0 loss + age")
    res += fit_cox(d, ["loss_1q32"] + [c for c in ["age", "sex"] if c in have], log,
                   "M1 loss + age + sex")
    res += fit_cox(d, ["loss_1q32", "gain1q"] + [c for c in ["age", "sex"] if c in have], log,
                   "M2 M1 + gain1q")
    res += fit_cox(d, ["loss_1q32", "gain1q"] + have, log, "M3 M2 + ISS + HRD + log10(BP_total)")
    d["loss_x_gain"] = d["loss_1q32"] * d["gain1q"]
    res += fit_cox(d, ["loss_1q32", "gain1q", "loss_x_gain"]
                   + [c for c in ["age", "sex"] if c in have], log, "M4 M2 + loss x gain")
    for label, sub in [("M5 loss + age + sex, patients WITHOUT 1q gain", d[d["gain1q"] == 0]),
                       ("M6 loss + age + sex, patients WITH 1q gain", d[d["gain1q"] == 1])]:
        res += fit_cox(sub, ["loss_1q32"] + [c for c in ["age", "sex"] if c in have], log, label)
    # same models with the region-mean call, to check the result does not hinge on
    # identical breakpoints
    d2 = d.copy()
    d2["loss_1q32"] = d2["loss_1q32_region"]
    res += fit_cox(d2, ["loss_1q32", "gain1q"] + [c for c in ["age", "sex"] if c in have], log,
                   "M2r region-mean call + gain1q + age + sex")
    pd.DataFrame(res).to_csv(os.path.join(out, "A3_cox_models.tsv"), sep="\t", index=False)
    log()
    log("Reading guide:")
    log("  - If the M0/M1 HR (~0.70 in the manuscript) moves toward 1 in M2/M3, the")
    log("    'protective' loss was standing in for absence of 1q gain.")
    log("  - If pct_gain_in_loss is far below pct_gain_in_noLoss (A2), loss and gain")
    log("    are close to mutually exclusive: same conclusion.")
    log("  - If the HR holds in M2, M3 and within M5, and A1 shows losses that extend")
    log("    into unique flanks, the signal deserves orthogonal validation.")
    log.save(os.path.join(out, "summary.txt"))
    print(f"\nAll tables written to: {out}")


if __name__ == "__main__":
    main()
