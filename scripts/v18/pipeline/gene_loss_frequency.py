"""Loss and gain frequency per gene (high-confidence segments, one sample per patient), and loss of chromosome Y
by age in men.

Manuscript item: gene-level values quoted in the Results and in Table 5B (13q14, 17p13, 1p32, 1q21).
Gene coordinates are approximate hg38 coordinates; check them in Ensembl before citing.
Inputs:  <run>/processed/combined_cnvs_classified_adjusted.tsv, <run>/results/survival_features_merged.tsv
Outputs: TSV given as second argument (manuscript_tables/v18/gene_loss_frequency.tsv)
Usage:   python gene_loss_frequency.py <run folder> <output.tsv>
"""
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
    rows.append(dict(gene=g,chr=c,start=a,end=b,N=N,loss_mono=len(mono),pct_mono=round(100*len(mono)/N,1),homdel=len(hom),pct_hom=round(100*len(hom)/N,1),
                     any_loss=len(mono|hom),pct_loss=round(100*len(mono|hom)/N,1),gain=len(gain),pct_gain=round(100*len(gain)/N,1)))
t=pd.DataFrame(rows); t.to_csv(OUT,sep='\t',index=False); print(t.to_string(index=False))
# loss of Y x age (men)
sf=pd.read_csv(RR+'/results/survival_features_merged.tsv',sep='\t')
y=set(s[(s.Chromosome=='Y')&(s.Start==11305001)&(s.End==11306000)&s.CNV_Type_Ajustado.str.startswith('Homoz')].Participant_ID)
m=sf[(sf.sex=='male')&sf.BP_total.notna()]; a=m[m.Participant_ID.isin(y)].age; b=m[~m.Participant_ID.isin(y)].age
print('LoY men',len(a),'/',len(m),'median age',a.median(),b.median(),'MW p',round(stats.mannwhitneyu(a,b).pvalue,3))
