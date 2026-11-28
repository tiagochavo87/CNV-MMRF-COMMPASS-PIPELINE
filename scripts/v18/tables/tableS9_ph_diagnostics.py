"""Proportional-hazards diagnostics (Schoenfeld residuals) for the main Cox models.

Manuscript item: Supplementary Table S9 (A).
Inputs:  V18 results: os_df_patient_level.tsv, breakpoint_metrics_per_patient.tsv, hrd/hrd_classification.tsv;
         03_resultados_preliminares/1q32_V18/patient_features_1q.tsv (from sensitivity/test_1q32_artifact.py)
Outputs: ph_tests.tsv (manuscript_tables/v18/tableS9_ph_tests.tsv) and model_data_907.tsv (patient-level model
         data used by tableS9_ph_rmst.py; not distributed), in the working directory
Usage:   python tableS9_ph_diagnostics.py
"""
import os
COMMPASS_ROOT = os.environ.get("COMMPASS_ROOT", ".")  # local copy of the project folder (see scripts/v18/README.md)
import pandas as pd,numpy as np,warnings;warnings.filterwarnings("ignore")
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test
B=COMMPASS_ROOT + "/V18_uma_amostra_por_paciente"
c=pd.read_csv(B+"/05_resultados_pipeline/results/os_df_patient_level.tsv",sep="\t")
c['time']=np.where(c['demographic.vital_status']=='Dead',c['demographic.days_to_death'],c['diagnoses.days_to_last_follow_up'])
c['event']=(c['demographic.vital_status']=='Dead').astype(int)
print([x for x in c.columns if 'iss' in x.lower() or 'age' in x.lower()])
bp=pd.read_csv(B+"/05_resultados_pipeline/results/breakpoint_metrics_per_patient.tsv",sep="\t")[['Participant_ID','BP_total']]
h=pd.read_csv(B+"/05_resultados_pipeline/results/hrd/hrd_classification.tsv",sep="\t"); h=h[[h.columns[0],'HRD_status']].rename(columns={h.columns[0]:'Participant_ID'})
g=pd.read_csv(B+"/03_resultados_preliminares/1q32_V18/patient_features_1q.tsv",sep="\t")[['patient','gain1q']].rename(columns={'patient':'Participant_ID'})
d=c.merge(bp).merge(h).merge(g); d=d[d.time>0]
d['t']=d.time/365.25; d['age']=d['demographic.age_at_index']/10; d['male']=(d['demographic.gender'].str.lower()=='male').astype(int)
iss=d['diagnoses.iss_stage'].astype(str).str.extract(r'(I{1,3})$')[0].map({'I':1,'II':2,'III':3}); d['iss']=iss
d['hrd']=(d.HRD_status=='HRD').astype(int); d['bp_high']=(d.BP_total>1128).astype(int); d['log10bp_sd']=np.log10(d.BP_total); d['log10bp_sd']=(d.log10bp_sd-d.log10bp_sd.mean())/d.log10bp_sd.std()
print("n",len(d),"events",d.event.sum(),"ISS not null",d.iss.notna().sum())
models={"BP>1128 + ISS":['bp_high','iss'],"Full (BP>1128+ISS+HRD+age+sex)":['bp_high','iss','hrd','age','male'],
 "Full + 1q gain":['bp_high','iss','hrd','age','male','gain1q'],"log10(BP)+HRD+age+sex":['log10bp_sd','hrd','age','male']}
out=[]
for name,cols in models.items():
  x=d[['t','event']+cols].dropna(); m=CoxPHFitter().fit(x,'t','event')
  r=proportional_hazard_test(m,x,time_transform='rank')
  ph=r.summary['p']
  for v in cols: out.append((name,len(x),int(x.event.sum()),v,round(m.hazard_ratios_[v],2),round(m.summary.loc[v,'exp(coef) lower 95%'],2),round(m.summary.loc[v,'exp(coef) upper 95%'],2),round(m.summary.loc[v,'p'],4),round(float(ph[v]),3)))
o=pd.DataFrame(out,columns=['model','n','events','var','HR','lo','hi','p','p_Schoenfeld']);pd.set_option('display.width',200);print(o.to_string(index=False))
o.to_csv("ph_tests.tsv",sep="\t",index=False); d.to_csv("model_data_907.tsv",sep="\t",index=False)
