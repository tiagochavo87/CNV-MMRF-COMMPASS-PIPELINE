"""1q gain measured in unique sequence (1q21.3 and 1q23-1q31) at three log2 thresholds, and overall survival.

Manuscript item: 1q gain results (Results; model M6 in Figure 4 and Supplementary Table S7).
Inputs:  patient_features_1q.tsv (from test_1q32_artifact.py), <results>/survival_features_merged.tsv,
         <results>/hrd/hrd_classification.tsv, <results>/os_df_patient_level.tsv
Outputs: TSV given as third argument (one row per threshold and model)
Usage:   python gain1q_unique_sequence.py <patient_features_1q.tsv> <results folder> <output.tsv>
"""
import pandas as pd, numpy as np, sys, warnings
warnings.filterwarnings('ignore')
from lifelines import CoxPHFitter
F,RES,OUT=sys.argv[1],sys.argv[2],sys.argv[3]
f=pd.read_csv(F,sep='\t'); pid=[c for c in f.columns if c.lower() in('patient','participant_id')][0]
sf=pd.read_csv(RES+'/survival_features_merged.tsv',sep='\t')[['Participant_ID','time','event','age','sex','BP_total']]
h=pd.read_csv(RES+'/hrd/hrd_classification.tsv',sep='\t')[['Participant_ID','HRD_status']]
o=pd.read_csv(RES+'/os_df_patient_level.tsv',sep='\t',low_memory=False)[['Participant_ID','diagnoses.iss_stage']]
d=sf.merge(h,on='Participant_ID').merge(o,on='Participant_ID').merge(f,left_on='Participant_ID',right_on=pid)
d=d[(d.time>0)&d.BP_total.notna()].copy()
d['age_z']=(d.age-d.age.mean())/d.age.std(); d['male']=(d.sex=='male').astype(int); d['HRD']=(d.HRD_status=='HRD').astype(int)
d['BP_high']=(d.BP_total>1128).astype(int); d['ISS']=d['diagnoses.iss_stage'].map({'I':1,'II':2,'III':3})
rows=[]
for thr in ['0.1613','0.3','0.5']:
    g=f'gain1q_{thr}'; x=d[d[g].notna()].copy(); x['gain']=x[g].astype(int)
    n=int(x.gain.sum()); ev1=int(x[x.gain==1].event.sum()); ev0=int(x[x.gain==0].event.sum())
    for name,cov in [('age+sex',['age_z','male']),('ISS+HRD+age+sex+BP_high',['ISS','HRD','age_z','male','BP_high'])]:
        y=x.dropna(subset=cov); s=CoxPHFitter().fit(y[['time','event','gain']+cov],'time','event').summary.loc['gain']
        rows.append(dict(threshold=thr,n_total=len(x),n_gain=n,pct=round(100*n/len(x),1),deaths_gain=ev1,deaths_no_gain=ev0,n_no_gain=len(x)-n,model=name,n_model=len(y),
                         HR=round(s['exp(coef)'],2),lo=round(s['exp(coef) lower 95%'],2),hi=round(s['exp(coef) upper 95%'],2),p=float(f"{s['p']:.3g}")))
t=pd.DataFrame(rows); t.to_csv(OUT,sep='\t',index=False); print(t.to_string(index=False))
