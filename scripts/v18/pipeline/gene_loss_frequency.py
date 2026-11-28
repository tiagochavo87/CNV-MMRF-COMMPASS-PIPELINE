"""Frequência de perda por gene (segmentos de alta confiança, uma amostra por paciente).
Coordenadas hg38 aproximadas dos genes; conferir no Ensembl antes de citar."""
import pandas as pd, numpy as np, sys
from scipy import stats
RR=sys.argv[1]; OUT=sys.argv[2]
G={'RB1':('13',48303751,48481890),'MIR15A/MIR16-1':('13',50048973,50049201),'DLEU2':('13',49982552,50125720),'DLEU1':('13',50082169,50592603),
   'TP53':('17',7661779,7687550),'CDKN2C':('1',50960745,50974634),'CKS1B':('1',154974681,154979251)}
s=pd.read_csv(RR+'/processed/combined_cnvs_classified_adjusted.tsv',sep='\t',usecols=['Chromosome','Start','End','Participant_ID','Segment_Mean','CNV_Type_Ajustado'],dtype={'Chromosome':str})
N=s.Participant_ID.nunique(); rows=[]
for g,(c,a,b) in G.items():
    x=s[(s.Chromosome==c)&(s.Start<=b)&(s.End>=a)]
    def n(pat): return x[x.CNV_Type_Ajustado.str.contains(pat)].Participant_ID.nunique()
    hom=set(x[x.CNV_Type_Ajustado.str.startswith('Homoz')].Participant_ID); mono=set(x[x.CNV_Type_Ajustado.str.startswith('Loss')].Participant_ID)-hom
    gain=set(x[x.CNV_Type_Ajustado.str.contains('Gain|High')].Participant_ID)
    rows.append(dict(gene=g,chr=c,inicio=a,fim=b,N=N,perda_mono=len(mono),pct_mono=round(100*len(mono)/N,1),del_homozigota=len(hom),pct_hom=round(100*len(hom)/N,1),
                     qualquer_perda=len(mono|hom),pct_perda=round(100*len(mono|hom)/N,1),ganho=len(gain),pct_ganho=round(100*len(gain)/N,1)))
t=pd.DataFrame(rows); t.to_csv(OUT,sep='\t',index=False); print(t.to_string(index=False))
# LoY x idade (homens)
sf=pd.read_csv(RR+'/results/survival_features_merged.tsv',sep='\t')
y=set(s[(s.Chromosome=='Y')&(s.Start==11305001)&(s.End==11306000)&s.CNV_Type_Ajustado.str.startswith('Homoz')].Participant_ID)
m=sf[(sf.sex=='male')&sf.BP_total.notna()]; a=m[m.Participant_ID.isin(y)].age; b=m[~m.Participant_ID.isin(y)].age
print('LoY homens',len(a),'/',len(m),'mediana idade',a.median(),b.median(),'MW p',round(stats.mannwhitneyu(a,b).pvalue,3))
