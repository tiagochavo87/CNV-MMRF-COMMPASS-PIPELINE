"""Breakpoint burden per cytoband (structural instability).

Manuscript item: Table 3 (cytobands with the highest structural-instability burden).
Inputs:  <run>/processed/combined_cnvs_filtrado_somatica.txt and <run>/processed/cytoBand_hg38.tsv for the V17 and
         V18 runs (folders run_v17/outputs/run_V17_controle and run_v18/outputs/run_V18_uma_amostra)
Outputs: table3_cytoband_instability.tsv (V18; columns band, total, median, patients); top bands printed for both runs
Usage:   python cytoband_instability_table3.py   (from the folder that holds run_v17/ and run_v18/)
"""
import pandas as pd, numpy as np, sys
def run(RR):
    hc=pd.read_csv(RR+'/processed/combined_cnvs_filtrado_somatica.txt',sep='\t',usecols=['Chromosome','Start','End','Participant_ID'],dtype={'Chromosome':str})
    cy=pd.read_csv(RR+'/processed/cytoBand_hg38.tsv',sep='\t',dtype={'Chromosome':str})
    bp=pd.concat([hc[['Participant_ID','Chromosome','Start']].rename(columns={'Start':'pos'}),hc[['Participant_ID','Chromosome','End']].rename(columns={'End':'pos'})])
    out=[]
    for c,g in bp.groupby('Chromosome'):
        k=cy[cy.Chromosome==c].sort_values('Start'); 
        idx=np.searchsorted(k.Start.values,g.pos.values,side='right')-1
        ok=(idx>=0)&(g.pos.values<k.End.values[np.clip(idx,0,len(k)-1)])
        gg=g[ok].copy(); gg['sub']=k.Cytoband.values[idx[ok]]; out.append(gg)
    b=pd.concat(out); b['band']=b.Chromosome+b['sub'].str.replace(r'\.\d+$','',regex=True)
    per=b.groupby(['band','Participant_ID']).size().rename('n').reset_index()
    t=per.groupby('band').agg(total=('n','sum'),median=('n','median'),patients=('Participant_ID','nunique')).sort_values('total',ascending=False)
    return t,b
if __name__=='__main__':
    for lab,RR in [('V17','run_v17/outputs/run_V17_controle'),('V18','run_v18/outputs/run_V18_uma_amostra')]:
        t,b=run(RR); print(lab); print(t.head(16).to_string())
        if lab=='V18': t.reset_index().to_csv('table3_cytoband_instability.tsv',sep='\t',index=False)
