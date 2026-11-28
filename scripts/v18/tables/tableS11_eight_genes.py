"""Cobertura e resultado de 8 genes (pedido de 19/11/2026), pela mesma regra de tsg_inactivation_analysis.py
(deleção que sobrepõe o gene; LoF de alta confiança; Cox contra o selvagem com n >= 10 por grupo).
Seis genes estão no COSMIC CGC Tier 1 (análise oficial, com FDR); KDM1A e DIS3 não estão e são calculados à parte, sem FDR."""
import os
COMMPASS_ROOT = os.environ.get("COMMPASS_ROOT", ".")  # local copy of the project folder (see scripts/v18/README.md)
import pandas as pd, numpy as np
from statsmodels.duration.hazard_regression import PHReg
B=COMMPASS_ROOT + "/"
G={"BRCA1":None,"BRCA2":None,"ATM":None,"PALB2":None,"TP53":None,"CDKN2A":None,
   "KDM1A":("1",23019467,23083689,"1p36.12"),"DIS3":("13",72752168,72781900,"13q22.1")}
cgc=pd.read_csv(B+"03_dados_processados/entradas_externas/Cosmic_CancerGeneCensus_v104_GRCh38.tsv.gz",sep="\t")
for g in G:
    if G[g] is None:
        r=cgc[cgc.GENE_SYMBOL==g].iloc[0]; G[g]=(str(r.CHROMOSOME),int(r.GENOME_START),int(r.GENOME_STOP),r.CHR_BAND)
cl=pd.read_csv(B+"V18_uma_amostra_por_paciente/05_resultados_pipeline/results/os_df_patient_level.tsv",sep="\t")
cl=cl[["Participant_ID","demographic.vital_status","demographic.days_to_death","diagnoses.days_to_last_follow_up"]]
cl.columns=["pid","vs","dd","dfu"]; cl["time"]=np.where(cl.vs=="Dead",cl.dd,cl.dfu); cl["event"]=(cl.vs=="Dead").astype(int)
cnv=pd.read_csv(B+"V18_uma_amostra_por_paciente/01_entrada/combined_cnvs_filtrado_somatica_uma_amostra.txt",sep="\t")
cnv["Chromosome"]=cnv.Chromosome.astype(str).str.replace("chr",""); cnv["pid"]=cnv.Participant_ID.astype(str).str.extract(r"(MMRF_\d+)")[0]
cp=set(cnv.pid); cl=cl[cl.time.notna()&(cl.time>0)&cl.pid.isin(cp)].copy(); cl["ty"]=cl.time/365.25
v=cnv.CNV_Type_Ajustado.astype(str).str.lower()
cnv["cls"]=np.where(v.str.contains("homozygous")|v.str.contains("0 cop"),2,np.where(v.str.contains("loss")|v.str.contains("1 cop"),1,0))
gain=v.str.contains("gain")|v.str.contains("amplif")
mu=pd.read_excel(B+"03_dados_processados/entradas_externas/MMRF-Commpass_somaticmutations_all.xlsx")
mu["pid"]=mu["sample"].str.extract(r"(MMRF_\d+)")[0]
LOF={'stop_gained','frameshift_variant','splice_donor_variant','splice_acceptor_variant','stop_lost','start_lost'}
mut_pids=set(mu.pid)
def cox(st):
    d=cl.copy(); d["s"]=d.pid.map(st).fillna("WT"); out={}
    cols=[k for k in ("Monoallelic","Biallelic") if (d.s==k).sum()>=10]
    if not cols: return out
    X=pd.DataFrame({k:(d.s==k).astype(float) for k in cols})
    r=PHReg(d.ty,X,status=d.event,ties="efron").fit()
    for j,k in enumerate(cols):
        lo,hi=np.exp(r.conf_int()[j]); out[k]=(np.exp(r.params[j]),lo,hi,r.pvalues[j])
    return out
rows=[]
N=len(cl)
for g,(c,s,e,band) in G.items():
    seg=cnv[(cnv.Chromosome==c)&(cnv.Start<=e)&(cnv.End>=s)]
    sev=seg[seg.cls>0].groupby("pid").cls.max()
    ngain=seg[gain.loc[seg.index]].pid.nunique()
    lof=mu[(mu.gene==g)&mu.effect.isin(LOF)].groupby("pid").size()
    anym=mu[mu.gene==g].pid.nunique()
    st_cn={p:("Biallelic" if x==2 else "Monoallelic") for p,x in sev.items() if p in set(cl.pid)}
    st_cb={}
    for p in cl.pid:
        h=sev.get(p,0); l=lof.get(p,0)
        if h==2 or (h==1 and l>=1) or l>=2: st_cb[p]="Biallelic"
        elif h==1 or l==1: st_cb[p]="Monoallelic"
    a=cox(st_cn); b=cox(st_cb)
    n_mono=sum(v=="Monoallelic" for v in st_cn.values()); n_bi=sum(v=="Biallelic" for v in st_cn.values())
    n_mono2=sum(v=="Monoallelic" for v in st_cb.values()); n_bi2=sum(v=="Biallelic" for v in st_cb.values())
    f=lambda t: f"{t[0]:.2f} ({t[1]:.2f}–{t[2]:.2f}); p = {t[3]:.3f}" if t else "não testado (n < 10)"
    rows.append(dict(gene=g,banda=band,cgc_tier1=g not in("KDM1A","DIS3"),N=N,
        perda_1=n_mono,perda_2=n_bi,ganho=int(ngain),
        lof_pac=int((lof>0).reindex(list(cl.pid)).fillna(False).sum()),qualquer_mut_pac=int(len(set(mu[mu.gene==g].pid)&set(cl.pid))),
        comb_mono=n_mono2,comb_bi=n_bi2,
        HR_perda1=f(a.get("Monoallelic")),HR_perda2=f(a.get("Biallelic")),HR_comb_bi=f(b.get("Biallelic")),HR_comb_mono=f(b.get("Monoallelic"))))
t=pd.DataFrame(rows); pd.set_option("display.width",300); print(t.to_string(index=False))
print("pacientes com dado de mutação entre os",N,":",len(mut_pids&set(cl.pid)))
t.to_csv(B+"V18_uma_amostra_por_paciente/09_maxstat/tabela_8_genes.tsv",sep="\t",index=False)
