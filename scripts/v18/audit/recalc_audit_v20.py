"""Recálculos independentes usados na AUDITORIA_NUMEROS_V20.md (12/11/2026).
Entrada: V18 (uma amostra por paciente). Saída: recalculo_auditoria_v20.txt nesta pasta.
Uso: python recalculo_auditoria_v20.py"""
import os
COMMPASS_ROOT = os.environ.get("COMMPASS_ROOT", ".")  # local copy of the project folder (see scripts/v18/README.md)
import os, sys, numpy as np, pandas as pd
from scipy.stats import fisher_exact
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.duration.survfunc import SurvfuncRight

B = COMMPASS_ROOT + "/"
V = B + "/V18_uma_amostra_por_paciente"
R = V + "/05_resultados_pipeline/results"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "recalculo_auditoria_v20.txt")
log = open(OUT, "w", encoding="utf8")
def p(*a):
    print(*a); print(*a, file=log)

seg = pd.read_csv(V + "/01_entrada/combined_cnvs_classified_adjusted_uma_amostra.tsv", sep="\t",
                  usecols=["Chromosome", "Start", "End", "Participant_ID", "CNV_Type_Ajustado"], dtype={"Chromosome": str})
hc = seg[~seg.CNV_Type_Ajustado.str.contains("Neutral|Uncertain")]
p("Segmentos", len(seg), "alta confiança", len(hc))

# 1. Coorte e Tabela 1
o = pd.read_csv(R + "/os_df_patient_level.tsv", sep="\t", low_memory=False)
sel = pd.read_csv(V + "/01_entrada/selecao_amostras_908.tsv", sep="\t")
a = o[o.Participant_ID.isin(sel.Participant_ID)]
p("\n[Tabela 1] coorte completa", len(o), "óbitos", o.event.sum(), "homens", (o["demographic.gender"] == "male").sum(),
  o["diagnoses.iss_stage"].value_counts().to_dict(), "seguimento mediano (dias)", o.time.median(), "máx", o.time.max())
p("[Tabela 1] subcoorte", len(a), "óbitos", a.event.sum(), "homens", (a["demographic.gender"] == "male").sum(),
  a["diagnoses.iss_stage"].value_counts().to_dict(), "seguimento mediano (dias)", a.time.median(), "máx", a.time.max())
p("visita da amostra escolhida", sel.visit.value_counts().to_dict())
v = a[a.time > 0]
iv = v[v["diagnoses.iss_stage"].isin(["I", "II", "III"])]
p("ISS válido", len(iv), "óbitos", iv.event.sum(), "mortalidade por estágio (%)",
  {k: (round(100 * x.event.mean(), 1), x.event.sum(), len(x)) for k, x in iv.groupby("diagnoses.iss_stage")})
p("seguimento mediano (KM reverso, anos)", round(SurvfuncRight(v.time / 365.25, 1 - v.event).quantile(0.5), 2),
  "em risco aos 4 anos", (v.time / 365.25 >= 4).sum())

# 2. Breakpoints por citobanda e cromossomo
cb = pd.read_csv(B + "/03_dados_processados/cytoBand_hg38.tsv", sep="\t", dtype={"Chromosome": str})
cb["Chromosome"] = cb.Chromosome.str.replace("chr", "")
bp = pd.concat([hc.assign(pos=hc.Start), hc.assign(pos=hc.End)])
out = []
for c, g in bp.groupby("Chromosome"):
    b = cb[cb.Chromosome == c].sort_values("Start")
    i = np.clip(np.searchsorted(b.End.values, g.pos.values, side="left"), 0, len(b) - 1)
    out.append(g.assign(sub=b.Cytoband.values[i]))
bp = pd.concat(out); bp["band"] = bp.Chromosome + bp["sub"].str.split(".").str[0]
pts = hc.Participant_ID.unique()
p("\n[Breakpoints] total", len(bp))
for band in ["14q32", "13q21", "13q31", "13q14", "13q12", "1q21", "13q33", "1p36", "13q13", "14q21"]:
    x = bp[bp.band == band]; pp = x.groupby("Participant_ID").size()
    p(f"  {band}: total {len(x)}; pacientes com >=1 quebra {len(pp)}; mediana entre afetados {pp.median()}")
x = bp[(bp.Chromosome == "14") & (bp["sub"] == "q32.33")]
p("  14q32.33", len(x), "fração deleção homozigota em 14q32", round((bp[bp.band == "14q32"].CNV_Type_Ajustado.str.startswith("Homo")).mean(), 3))
keep = bp[~bp["sub"].str.match(r"^[pq]11") & (bp.band != "8p23") & (bp.Chromosome != "Y")]
p("[Cromossomos] removidas (p11/q11, 8p23, Y):", len(bp) - len(keep), "restantes", len(keep))
for lab, X in [("todas as bandas", bp), ("sem p11/q11, 8p23, Y", keep)]:
    p(" ", lab)
    for c in X.Chromosome.value_counts().index[:7]:
        y = X[X.Chromosome == c]; pp = y.groupby("Participant_ID").size().reindex(pts, fill_value=0)
        bins = (y.pos // 1_000_000).value_counts().head(3)
        info = "; ".join(f"{k}-{k+1} Mb {y[(y.pos // 1_000_000) == k]['sub'].mode()[0]} ({n}; {y[(y.pos // 1_000_000) == k].Participant_ID.nunique()})" for k, n in bins.items())
        p(f"    chr{c}: {len(y)} ({100 * len(y) / len(X):.2f}%); média {pp.mean():.1f}; mediana {pp.median()}; {info}")

# 3. Perda em 13q14 (MIR15A/MIR16-1) e coocorrência
loss = hc[hc.CNV_Type_Ajustado.str.contains("Loss|Homozygous")]
def perda(c, s, e): return set(loss[(loss.Chromosome == c) & (loss.Start <= e) & (loss.End >= s)].Participant_ID)
mir = perda("13", 50048973, 50049201); rb1 = perda("13", 48303751, 48481890)
sf = pd.read_csv(R + "/survival_features_merged.tsv", sep="\t")[["Participant_ID", "time", "event", "age", "sex", "BP_total"]]
h = pd.read_csv(R + "/hrd/hrd_classification.tsv", sep="\t")[["Participant_ID", "HRD_status"]]
g = pd.read_csv(V + "/03_resultados_preliminares/1q32_V18/patient_features_1q.tsv", sep="\t")[["patient", "gain1q"]].rename(columns={"patient": "Participant_ID"})
d = sf.merge(h, on="Participant_ID").merge(o[["Participant_ID", "diagnoses.iss_stage"]], on="Participant_ID").merge(g, on="Participant_ID")
d["del"] = d.Participant_ID.isin(mir).astype(int); d["HRD"] = (d.HRD_status == "HRD").astype(int)
p("\n[13q14] perda MIR15A/MIR16-1 em 908:", d["del"].sum(), "| RB1:", d.Participant_ID.isin(rb1).sum())
v = d[d.time > 0].copy(); p("  com seguimento válido:", len(v), "com perda:", v["del"].sum())
for nm in ["gain1q", "HRD"]:
    t = pd.crosstab(v["del"], v[nm]); orr, pv = fisher_exact(t.values)
    p(f"  {nm}: {100 * t.loc[1, 1] / t.loc[1].sum():.1f}% com perda vs {100 * t.loc[0, 1] / t.loc[0].sum():.1f}% sem; OR {orr:.2f}; p {pv:.2g}")
for a_, b_ in [(0, 0), (1, 0), (0, 1), (1, 1)]:
    x = v[(v["del"] == a_) & (v.gain1q == b_)]; p(f"  perda {a_} ganho1q {b_}: n {len(x)}; óbitos {100 * x.event.mean():.1f}%")
v["age_z"] = (v.age - v.age.mean()) / v.age.std(); v["male"] = (v.sex == "male").astype(int)
v["ISS"] = v["diagnoses.iss_stage"].map({"I": 1, "II": 2, "III": 3}); v["BP_high"] = (v.BP_total > 1128).astype(int)
def cox(df, cov):
    df = df.dropna(subset=cov); m = PHReg(df.time, df[cov], status=df.event, ties="efron").fit()
    b, se = m.params[0], m.bse[0]; return f"HR {np.exp(b):.2f} ({np.exp(b - 1.96 * se):.2f}-{np.exp(b + 1.96 * se):.2f}); p {m.pvalues[0]:.3f}; n {len(df)}"
p("  Cox idade+sexo:", cox(v, ["del", "age_z", "male"]))
p("  Cox ISS+HRD+ganho1q+BP>1128+idade+sexo:", cox(v, ["del", "ISS", "HRD", "gain1q", "BP_high", "age_z", "male"]))
v["int"] = v["del"] * v.gain1q
m = PHReg(v.time, v[["del", "gain1q", "int", "age_z", "male"]], status=v.event, ties="efron").fit()
p("  interação perda x ganho1q: p", round(m.pvalues[2], 3))

# 4. 2q13 e BCL2L11 (coordenadas hg38 aproximadas de BCL2L11: 111.120.914-111.168.444)
p("\n[2q13] pacientes com perda na janela 2:111-112 Mb:", loss[(loss.Chromosome == "2") & (loss.Start <= 112_000_000) & (loss.End >= 111_000_001)].Participant_ID.nunique())
bb = seg[(seg.Chromosome == "2") & (seg.Start <= 111168444) & (seg.End >= 111120914)]
st = bb.groupby("Participant_ID").CNV_Type_Ajustado.agg(lambda s: "perda" if s.str.contains("Loss|Homo").any() else ("neutro" if s.str.contains("Neutral").all() else "outro"))
p("  BCL2L11:", st.value_counts().to_dict(), "| distância do segmento recorrente ao fim do gene (pb):", 111254001 - 111168444)

# 5. Recorrência exata
e = pd.read_csv(R + "/cnv_recurrence_by_segmentid_exact__by_patient.tsv", sep="\t"); n = e.n_patients
p("\n[Recorrência exata] eventos", len(e), "% privados", round(100 * (n == 1).mean(), 2), "P75", n.quantile(.75), "P95", n.quantile(.95),
  ">=10", round(100 * (n >= 10).mean(), 2), ">50", round(100 * (n > 50).mean(), 2))
for sid in ["21:8396001-8406000", "8:85773001-85812000", "18:20926001-20927000"]:
    c, ab = sid.split(":"); s0 = int(ab.split("-")[0]); r = cb[(cb.Chromosome == c) & (cb.Start <= s0) & (cb.End >= s0)]
    p(f"  {sid}: citobanda {c}{r.Cytoband.iloc[0]}")
pr = pd.read_csv(R + "/prediction_dataset_top50_bins1Mb.tsv", sep="\t")
p("[Hotspots] HotspotScore_topK/BP_total por paciente: mediana", round((pr.HotspotScore_topK / pr.BP_total).median(), 3))
log.close()
