"""Follow-up, events per variable, Schoenfeld tests for the 13q14 and CDKN2C models, and restricted mean survival
time (RMST) up to 4 years.

Manuscript item: Supplementary Table S9 (A and B); median follow-up quoted in the Results.
Inputs:  model_data_907.tsv (from tableS9_ph_diagnostics.py); V18 01_entrada/combined_cnvs_filtrado_somatica_uma_amostra.txt;
         tsgrun_v18_907/ab1_perda_alelica_per_patient.tsv (tumor suppressor gene run, strict allelic loss per patient)
Outputs: ph_tests2.tsv (manuscript_tables/v18/tableS9_ph_tests2.tsv), rmst.tsv (manuscript_tables/v18/tableS9B_rmst.tsv)
         and model_data_907b.tsv (used by
         tableS9_firth.R and figures/fig3_fig4_km_forest.py; not distributed), in the working directory
Usage:   python tableS9_ph_rmst.py
"""
import os
COMMPASS_ROOT = os.environ.get("COMMPASS_ROOT", ".")  # local copy of the project folder (see scripts/v18/README.md)
import pandas as pd,numpy as np,warnings;warnings.filterwarnings("ignore")
from lifelines import CoxPHFitter,KaplanMeierFitter
from lifelines.statistics import proportional_hazard_test
from lifelines.utils import restricted_mean_survival_time as rmst
B=COMMPASS_ROOT + "/V18_uma_amostra_por_paciente"
d=pd.read_csv("model_data_907.tsv",sep="\t")
seg=pd.read_csv(B+"/01_entrada/combined_cnvs_filtrado_somatica_uma_amostra.txt",sep="\t",usecols=['Chromosome','Start','End','Participant_ID','CNV_Type_Ajustado'])
s=seg[(seg.Chromosome.astype(str).str.replace('chr','')=='13')&(seg.Start<=50049201)&(seg.End>=50048973)&seg.CNV_Type_Ajustado.str.contains('Loss|Homozygous')]
d['del13q14']=d.Participant_ID.isin(set(s.Participant_ID)).astype(int)
pp=pd.read_csv("tsgrun_v18_907/ab1_perda_alelica_per_patient.tsv",sep="\t")
d['CDKN2C_bi']=d.Participant_ID.isin(set(pp[(pp.gene=='CDKN2C')&(pp.status=='Biallelic')].pid)).astype(int)
print("n",len(d),"events",d.event.sum(),"del13q14",d.del13q14.sum(),"CDKN2C bi",d.CDKN2C_bi.sum())
# follow-up
km=KaplanMeierFitter().fit(d.t,1-d.event); print("median follow-up (reverse KM), years",round(km.median_survival_time_,2),"| censored %",round(100*(1-d.event.mean()),1))
k=KaplanMeierFitter().fit(d.t,d.event); print("OS at 3/5 years",[round(float(k.survival_function_at_times(x).iloc[0]),3) for x in [3,5]],"median OS",k.median_survival_time_,"max t",round(d.t.max(),2))
print("at risk at 3/5 years",(d.t>=3).sum(),(d.t>=5).sum())
models={"Full + 1q gain":['bp_high','iss','hrd','age','male','gain1q'],
"13q14 + age + sex":['del13q14','age','male'],"13q14 full":['del13q14','iss','hrd','age','male','gain1q','bp_high'],
"CDKN2C biallelic":['CDKN2C_bi'],"CDKN2C + ISS + age + sex":['CDKN2C_bi','iss','age','male']}
out=[]
for name,cols in models.items():
  x=d[['t','event']+cols].dropna(); m=CoxPHFitter().fit(x,'t','event')
  r=proportional_hazard_test(m,x,time_transform='rank').summary['p']
  # global test via sum of chi2? lifelines gives per-var; global: use km transform too
  for v in cols: out.append((name,len(x),int(x.event.sum()),round(x.event.sum()/len(cols),1),v,round(m.hazard_ratios_[v],2),round(m.summary.loc[v,'p'],4),round(float(r[v]),3)))
o=pd.DataFrame(out,columns=['model','n','ev','EPV','var','HR','p','p_PH']);pd.set_option('display.width',200);print(o.to_string(index=False))
o.to_csv("ph_tests2.tsv",sep="\t",index=False)
# RMST up to 4 years (Supplementary Table S9B; the manuscript uses 4 years because 57 patients remain at risk
# at 4 years and 3 at 5 years). The 5-year values are printed for reference only.
rows_rmst=[]
for tau in (4,5):
  print(f"\nRMST up to {tau} years (years lived within {tau} years)")
  for v in ['hrd','gain1q','bp_high','del13q14','CDKN2C_bi']:
    a=[];
    for g in [1,0]:
      x=d[d[v]==g]; f=KaplanMeierFitter().fit(x.t,x.event); a.append(rmst(f,t=tau))
    print(v,"with",round(a[0],2),"without",round(a[1],2),"diff",round(a[0]-a[1],2))
    rows_rmst.append(dict(horizon_years=tau,variable=v,RMST_present=round(a[0],2),RMST_absent=round(a[1],2),difference=round(a[0]-a[1],2)))
pd.DataFrame(rows_rmst).to_csv("rmst.tsv",sep="\t",index=False)
d.to_csv("model_data_907b.tsv",sep="\t",index=False)
