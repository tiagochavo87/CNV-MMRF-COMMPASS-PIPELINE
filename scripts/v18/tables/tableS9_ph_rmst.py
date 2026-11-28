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
print("n",len(d),"eventos",d.event.sum(),"del13q14",d.del13q14.sum(),"CDKN2C bi",d.CDKN2C_bi.sum())
# follow-up
km=KaplanMeierFitter().fit(d.t,1-d.event); print("seguimento mediano (KM reverso) anos",round(km.median_survival_time_,2),"| censurados %",round(100*(1-d.event.mean()),1))
k=KaplanMeierFitter().fit(d.t,d.event); print("SG 3/5 anos",[round(float(k.survival_function_at_times(x).iloc[0]),3) for x in [3,5]],"mediana SG",k.median_survival_time_,"max t",round(d.t.max(),2))
print("em risco aos 3/5 anos",(d.t>=3).sum(),(d.t>=5).sum())
models={"Completo + ganho 1q":['bp_high','iss','hrd','age','male','gain1q'],
"13q14 + idade + sexo":['del13q14','age','male'],"13q14 completo":['del13q14','iss','hrd','age','male','gain1q','bp_high'],
"CDKN2C bialelico":['CDKN2C_bi'],"CDKN2C + ISS + idade + sexo":['CDKN2C_bi','iss','age','male']}
out=[]
for name,cols in models.items():
  x=d[['t','event']+cols].dropna(); m=CoxPHFitter().fit(x,'t','event')
  r=proportional_hazard_test(m,x,time_transform='rank').summary['p']
  # global test via sum of chi2? lifelines gives per-var; global: use km transform too
  for v in cols: out.append((name,len(x),int(x.event.sum()),round(x.event.sum()/len(cols),1),v,round(m.hazard_ratios_[v],2),round(m.summary.loc[v,'p'],4),round(float(r[v]),3)))
o=pd.DataFrame(out,columns=['modelo','n','ev','EPV','var','HR','p','p_PH']);pd.set_option('display.width',200);print(o.to_string(index=False))
o.to_csv("ph_tests2.tsv",sep="\t",index=False)
# RMST at 5 years
print("\nRMST 5 anos (anos de vida em 5 anos)")
for v in ['hrd','gain1q','bp_high','del13q14','CDKN2C_bi']:
  a=[];
  for g in [1,0]:
    x=d[d[v]==g]; f=KaplanMeierFitter().fit(x.t,x.event); a.append(rmst(f,t=5))
  print(v,"com",round(a[0],2),"sem",round(a[1],2),"dif",round(a[0]-a[1],2))
d.to_csv("model_data_907b.tsv",sep="\t",index=False)
