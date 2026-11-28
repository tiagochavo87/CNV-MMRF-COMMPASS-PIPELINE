"""Supplementary Figure S12: segments flagged as probable technical artifacts (genome, 13q14, 1q21). N = 908.
Originally run as consecutive notebook cells (16/11/2026); kept as written apart from input paths.
Reference files expected in ../ref/ (relative to the working directory):
  GRCh38_segdups.bed.gz       GIAB v3.3 genome stratifications, segmental duplications (GRCh38)
  hg38-blacklist.v2.bed.gz    ENCODE blacklist v2 (Amemiya et al. 2019, github.com/Boyle-Lab/Blacklist)
  refGene.txt.gz              UCSC hg38 refGene table
Outputs: Fig_ideograma_artefatos_V20.png / .pdf in the working directory."""
import os
COMMPASS_ROOT = os.environ.get("COMMPASS_ROOT", ".")  # local copy of the project folder (see scripts/v18/README.md)
import pandas as pd, numpy as np
# seg.pkl: the V18 classified segment table (one sample per patient). If it is not present, read the TSV.
_seg_tsv=os.path.join(COMMPASS_ROOT,"V18_uma_amostra_por_paciente/01_entrada/combined_cnvs_classified_adjusted_uma_amostra.tsv")
s=pd.read_pickle("seg.pkl") if os.path.exists("seg.pkl") else pd.read_csv(_seg_tsv,sep="	",dtype={"Chromosome":str}); hc=s[~s.CNV_Type_Ajustado.str.contains("Neutral|Uncertain")].copy()
U=COMMPASS_ROOT + "/"
cb=pd.read_csv(U+"03_dados_processados/cytoBand_hg38.tsv",sep="\t",dtype={"Chromosome":str})
out=[]
for c,g in hc.groupby("Chromosome"):
    b=cb[cb.Chromosome==c].sort_values("Start"); bs=b.Start.values; be=b.End.values
    st=g.Start.values; en=g.End.values
    # overlap matrix chunked
    best=np.empty(len(g),dtype=object); 
    for i0 in range(0,len(g),20000):
        S=st[i0:i0+20000,None]; E=en[i0:i0+20000,None]
        ov=np.minimum(E,be[None])-np.maximum(S,bs[None])
        ov=np.where(ov>0,ov,-1)  # pyranges join requires overlap>0
        k=ov.argmax(1); ok=ov.max(1)>0
        bb=b.Cytoband.values[k].astype(object); bb[~ok]=None; best[i0:i0+20000]=bb
    out.append(g.assign(Cytoband=best))
hc=pd.concat(out); hc.to_pickle("hc_best.pkl")
def n(c,band,t): return hc[(hc.Chromosome==c)&(hc.Cytoband==band)&(hc.CNV_Type_Ajustado==t)].Participant_ID.nunique()
for a in [("13","q14.3","Loss (1 copy)"),("13","q14.2","Loss (1 copy)"),("1","q21.1","Gain (3 copies)"),("1","q21.1","High-level amplification (≥4 copies)"),("1","q21.1","Loss (1 copy)"),("1","q21.1","Homozygous deletion (0 copies)"),("17","p13.1","Loss (1 copy)")]:
    k=n(*a); print(a,k,round(100*k/908,2))
import pandas as pd, numpy as np
hc=pd.read_pickle("hc_best.pkl").reset_index(drop=True)
hc["len"]=hc.End-hc.Start
# filter E (pipeline) at breakpoint level
bp=pd.concat([hc[["Participant_ID","Chromosome","Start"]].rename(columns={"Start":"pos"}).assign(idx=hc.index,side="s"),
              hc[["Participant_ID","Chromosome","End"]].rename(columns={"End":"pos"}).assign(idx=hc.index,side="e")],ignore_index=True)
bp["shared"]=bp.groupby(["Chromosome","pos"]).Participant_ID.transform("nunique")
small=(hc.CNV_Type_Ajustado.str.startswith("Homo")&(hc.len<10000)).values
bp["B"]=bp.shared>=50; bp["C"]=small[bp.idx.values]; bp["D"]=bp.Chromosome.isin(["X","Y"])
bp["E"]=bp.B|bp.C|bp.D
print("filtro E % quebras:",round(100*bp.E.mean(),1),"B",round(100*bp.B.mean(),1),"C",round(100*bp.C.mean(),1),"D",round(100*bp.D.mean(),1), "n bp",len(bp))
# segdup fraction per segment
sd=pd.read_csv("../ref/GRCh38_segdups.bed.gz",sep="\t",header=None,names=["c","s","e"])
bl=pd.read_csv("../ref/hg38-blacklist.v2.bed.gz",sep="\t",header=None,names=["c","s","e","why"])
def frac(tr):
    f=np.zeros(len(hc))
    for c,g in hc.groupby("Chromosome"):
        t=tr[tr.c=="chr"+c].sort_values("s"); 
        # merge intervals
        m=[]
        for a,b in zip(t.s,t.e):
            if m and a<=m[-1][1]: m[-1][1]=max(m[-1][1],b)
            else: m.append([a,b])
        if not m: continue
        m=np.array(m); cs=np.concatenate([[0],np.cumsum(m[:,1]-m[:,0])])
        def covered(x):  # bp covered in [0,x)
            i=np.searchsorted(m[:,0],x,side="right")-1
            res=np.where(i>=0,cs[np.maximum(i,0)]+np.clip(x-m[np.maximum(i,0),0],0,(m[np.maximum(i,0),1]-m[np.maximum(i,0),0])),0)
            return res
        st=g.Start.values-1; en=g.End.values
        f[g.index]=(covered(en)-covered(st))/np.maximum(en-st,1)
    return f
hc["sd_frac"]=frac(sd); hc["bl_frac"]=frac(bl)
hc["bpE_any"]=False
e=bp[bp.E].idx.unique(); hc.loc[e,"bpE_any"]=True
hc["flag"]=hc.bpE_any|(hc.sd_frac>=0.5)|(hc.bl_frac>=0.5)
print("segmentos sinalizados %",round(100*hc.flag.mean(),1))
hc.to_pickle("hc_flag.pkl"); bp.to_pickle("bp.pkl")
def n(df,c,band,t): return df[(df.Chromosome==c)&(df.Cytoband==band)&(df.CNV_Type_Ajustado==t)].Participant_ID.nunique()
keep=hc[~hc.flag]
for a in [("13","q14.3","Loss (1 copy)"),("13","q14.2","Loss (1 copy)"),("1","q21.1","Gain (3 copies)"),("1","q21.1","High-level amplification (≥4 copies)"),("1","q21.1","Loss (1 copy)"),("1","q21.1","Homozygous deletion (0 copies)")]:
    print(a,"todos",n(hc,*a),"sem sinalizados",n(keep,*a))
x=hc[(hc.Chromosome=="13")&(hc.Start==52223001)&(hc.End==52308000)]; print(x[["sd_frac","bl_frac","bpE_any","flag"]].drop_duplicates())
import pandas as pd, numpy as np
hc=pd.read_pickle("hc_flag.pkl"); bp=pd.read_pickle("bp.pkl")
both=bp[bp.E].groupby("idx").size()
hc["bpE_both"]=False; hc.loc[both[both==2].index,"bpE_both"]=True
hc["flag"]=hc.bpE_both|(hc.sd_frac>=0.5)|(hc.bl_frac>=0.5)
print("seg sinalizados %",round(100*hc.flag.mean(),1), "por regra: bpE_both",round(100*hc.bpE_both.mean(),1),"sd",round(100*(hc.sd_frac>=.5).mean(),1),"bl",round(100*(hc.bl_frac>=.5).mean(),1))
hc.to_pickle("hc_flag2.pkl")
def n(df,c,band,t): return df[(df.Chromosome==c)&(df.Cytoband==band)&(df.CNV_Type_Ajustado==t)].Participant_ID.nunique()
keep=hc[~hc.flag]
for a in [("13","q14.3","Loss (1 copy)"),("13","q14.2","Loss (1 copy)"),("1","q21.1","Gain (3 copies)"),("1","q21.1","High-level amplification (≥4 copies)"),("1","q21.1","Loss (1 copy)"),("1","q21.1","Homozygous deletion (0 copies)"),("17","p13.1","Loss (1 copy)")]:
    print(a,"todos",n(hc,*a),"sem sinalizados",n(keep,*a))
loss=lambda d: d[d.CNV_Type_Ajustado.str.contains("Loss|Homo")]
def cov(d,c,p): x=loss(d); return x[(x.Chromosome==c)&(x.Start<=p)&(x.End>=p)].Participant_ID.nunique()
for p in [48.4e6,50.049e6,52.26e6,53e6]: print(p,cov(hc,"13",int(p)),cov(keep,"13",int(p)))
import pandas as pd, numpy as np
hc=pd.read_pickle("hc_flag2.pkl")
x=hc[(hc.Chromosome=="13")&hc.CNV_Type_Ajustado.str.contains("Loss")&(hc.Start<=50049000)&(hc.End>=50049000)&hc.flag]
print(x[["Start","End","len","sd_frac","bl_frac","bpE_both"]].describe().T[["min","50%","max"]]); print(x.groupby(["Start","End"]).size().sort_values().tail(5))
small=hc.CNV_Type_Ajustado.str.startswith("Homo")&(hc.len<10000)
hc["flag"]=(hc.sd_frac>=0.5)|(hc.bl_frac>=0.5)|small|(hc.bpE_both&(hc.len<1_000_000))
print("seg sinalizados %",round(100*hc.flag.mean(),1))
hc.to_pickle("hc_final.pkl")
keep=hc[~hc.flag]
def n(df,c,band,t): return df[(df.Chromosome==c)&(df.Cytoband==band)&(df.CNV_Type_Ajustado==t)].Participant_ID.nunique()
for a in [("13","q14.3","Loss (1 copy)"),("13","q14.2","Loss (1 copy)"),("1","q21.1","Gain (3 copies)"),("1","q21.1","High-level amplification (≥4 copies)"),("1","q21.1","Loss (1 copy)"),("1","q21.1","Homozygous deletion (0 copies)"),("17","p13.1","Loss (1 copy)")]:
    print(a,"todos",n(hc,*a),"sem sinalizados",n(keep,*a))
loss=lambda d: d[d.CNV_Type_Ajustado.str.contains("Loss|Homo")]
def cov(d,c,p): x=loss(d); return x[(x.Chromosome==c)&(x.Start<=p)&(x.End>=p)].Participant_ID.nunique()
for p in [48.4e6,50.049e6,52.26e6,53e6]: print(p,cov(hc,"13",int(p)),cov(keep,"13",int(p)))
import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":7,"axes.linewidth":0.6})
N=908
LOSS,GAIN,FLAG,SDC="#0072B2","#D55E00","#8C8C8C","#222222"
hc=pd.read_pickle("hc_final.pkl")
hc["flag"]=hc.flag|hc.Chromosome.isin(["X","Y"])
cb=pd.read_csv(COMMPASS_ROOT + "/03_dados_processados/cytoBand_hg38.tsv",sep="\t",dtype={"Chromosome":str})
sd=pd.read_csv("../ref/GRCh38_segdups.bed.gz",sep="\t",header=None,names=["c","s","e"]); sd["c"]=sd.c.str.replace("chr","")
bl=pd.read_csv("../ref/hg38-blacklist.v2.bed.gz",sep="\t",header=None,names=["c","s","e","w"]); bl["c"]=bl.c.str.replace("chr","")
rg=pd.read_csv("../ref/refGene.txt.gz",sep="\t",header=None)[[2,4,5,12]]; rg.columns=["c","s","e","g"]; rg["c"]=rg.c.str.replace("chr","")
stain={"gneg":"#ffffff","gpos25":"#c8c8c8","gpos50":"#999999","gpos75":"#666666","gpos100":"#333333","acen":"#c46a6a","gvar":"#b8cce4","stalk":"#e0e0e0"}
isloss=hc.CNV_Type_Ajustado.str.contains("Loss|Homo"); isgain=hc.CNV_Type_Ajustado.str.contains("Gain|High")
def ideo(ax,c,y,h,x0=None,x1=None,labels=False):
    b=cb[cb.Chromosome==c]
    if x0 is not None: b=b[(b.End>x0)&(b.Start<x1)]
    for _,r in b.iterrows():
        s,e=r.Start/1e6,r.End/1e6
        if x0 is not None: s,e=max(s,x0/1e6),min(e,x1/1e6)
        ax.add_patch(Rectangle((s,y),e-s,h,fc=stain.get(r.Stain,"#fff"),ec="#555",lw=0.3))
        if labels and e-s>0.35: ax.text((s+e)/2,y+h/2,("" if x0 else "")+r.Cytoband,ha="center",va="center",fontsize=5.5,
                                        color="white" if r.Stain in("gpos75","gpos100") else "black")
def binfreq(c,mask,L,step=1_000_000):
    nb=int(np.ceil(L/step)); out=np.zeros(nb)
    x=hc[mask&(hc.Chromosome==c)]
    sets=[set() for _ in range(nb)]
    for s,e,p in zip(x.Start.values//step,np.minimum(x.End.values//step,nb-1),x.Participant_ID.values):
        for k in range(s,e+1): sets[k].add(p)
    return np.array([len(z) for z in sets])/N*100
# ---------- figure ----------
fig=plt.figure(figsize=(7.2,9.6))
chroms=[str(i) for i in range(1,23)]+["X"]
L={c:cb[cb.Chromosome==c].End.max() for c in chroms}
gs=fig.add_gridspec(2,1,height_ratios=[1.55,1],hspace=0.12)
axA=fig.add_subplot(gs[0]); axA.set_xlim(-3,2*260); axA.axis("off")
cols=[chroms[:12],chroms[12:]]; rowh=10.0
axA.set_ylim(-12*rowh-8,4)
for ci,cl in enumerate(cols):
    xo=ci*268+8
    for ri,c in enumerate(cl):
        y=-ri*rowh-5; Lm=L[c]/1e6
        ideo_ax=axA
        for _,r in cb[cb.Chromosome==c].iterrows():
            axA.add_patch(Rectangle((xo+r.Start/1e6,y),(r.End-r.Start)/1e6,1.3,fc=stain.get(r.Stain,"#fff"),ec="none"))
        axA.add_patch(Rectangle((xo,y),Lm,1.3,fc="none",ec="#555",lw=0.3))
        s=sd[sd.c==c]
        for a,b in zip(s.s/1e6,s.e/1e6): axA.add_patch(Rectangle((xo+a,y-0.55),max(b-a,0.25),0.45,fc=SDC,ec="none"))
        axA.text(xo-2,y+0.65,c,ha="right",va="center",fontsize=6.5,fontweight="bold")
        xs=xo+np.arange(int(np.ceil(L[c]/1e6)))+0.5
        sc=3.4/100
        fg=binfreq(c,isgain&~hc.flag,L[c]); fl=binfreq(c,isloss&~hc.flag,L[c]); ff=binfreq(c,hc.flag,L[c])
        axA.bar(xs,fg*sc,width=1,bottom=y+1.5,color=GAIN,lw=0)
        axA.bar(xs,fl*sc,width=1,bottom=y+1.5+fg*sc,color=LOSS,lw=0)
        axA.bar(xs,-ff*sc,width=1,bottom=y-0.7,color=FLAG,lw=0)
# scale bar
axA.plot([270,270],[-12*rowh+1.5,-12*rowh+1.5+3.4],color="k",lw=0.6); axA.text(273,-12*rowh+3.2,"100% of patients",fontsize=5.5,va="center")
axA.legend(handles=[Patch(fc=GAIN,label="Gain (retained)"),Patch(fc=LOSS,label="Loss (retained)"),Patch(fc=FLAG,label="Flagged as probable technical artifact"),
                    Patch(fc=SDC,label="Segmental duplication (hg38)")],loc="lower left",bbox_to_anchor=(0.66,-0.07),fontsize=6,frameon=False,ncol=1)
axA.text(-3,4,"A",fontsize=11,fontweight="bold",va="top")
# ---------- zooms ----------
def pos_freq(c,x0,x1,mask,step=10_000):
    x=hc[mask&(hc.Chromosome==c)&(hc.End>=x0)&(hc.Start<=x1)]
    grid=np.arange(x0,x1,step); out=np.zeros(len(grid))
    # unique patients per grid point
    for i,p in enumerate(grid):
        out[i]=x[(x.Start<=p)&(x.End>=p)].Participant_ID.nunique()
    return grid/1e6,out/N*100
def zoom(sub,c,x0,x1,title,genes,bands,mode,letter):
    gz=sub.subgridspec(4,1,height_ratios=[0.5,0.42,0.7,2.4],hspace=0.08)
    a0=fig.add_subplot(gz[0]); a1=fig.add_subplot(gz[1],sharex=a0); a2=fig.add_subplot(gz[2],sharex=a0); a3=fig.add_subplot(gz[3],sharex=a0)
    for a in (a0,a1,a2): a.set_yticks([]); [sp.set_visible(False) for sp in a.spines.values()]; a.tick_params(bottom=False,labelbottom=False)
    a0.set_xlim(x0/1e6,x1/1e6); a0.set_ylim(0,1); ideo(a0,c,0.1,0.8,x0,x1,labels=True)
    a0.set_title(title,fontsize=7.5,loc="left",pad=2); a0.text(-0.02,1.35,letter,transform=a0.transAxes,fontsize=11,fontweight="bold",va="top",ha="right")
    a1.set_ylim(0,1)
    for a,b in zip(sd[(sd.c==c)&(sd.e>x0)&(sd.s<x1)].s,sd[(sd.c==c)&(sd.e>x0)&(sd.s<x1)].e): a1.add_patch(Rectangle((a/1e6,0.55),max((b-a)/1e6,0.01),0.35,fc=SDC,ec="none"))
    for a,b in zip(bl[(bl.c==c)&(bl.e>x0)&(bl.s<x1)].s,bl[(bl.c==c)&(bl.e>x0)&(bl.s<x1)].e): a1.add_patch(Rectangle((a/1e6,0.1),max((b-a)/1e6,0.01),0.35,fc="#B07AA1",ec="none"))
    a1.text(x0/1e6,0.72,"SegDup ",ha="right",va="center",fontsize=5.5); a1.text(x0/1e6,0.27,"ENCODE blacklist ",ha="right",va="center",fontsize=5.5)
    a2.set_ylim(0,1); lv=[0.75,0.3]
    for i,g in enumerate(genes):
        r=rg[(rg.g==g)&(rg.c==c)].iloc[0]; yy=[0.82,0.5,0.18][i%3]
        a2.add_patch(Rectangle((r.s/1e6,yy-0.07),max((r.e-r.s)/1e6,0.02),0.14,fc="k",ec="none"))
        a2.text(r.s/1e6+max((r.e-r.s)/1e6,0.02)+0.04,yy,g,fontsize=5.5,va="center",style="italic")
    if mode=="loss":
        g,fa=pos_freq(c,x0,x1,isloss); _,fr=pos_freq(c,x0,x1,isloss&~hc.flag)
        a3.fill_between(g,fa,step="mid",color=FLAG,alpha=0.45,lw=0,label="Loss, all segments")
        a3.step(g,fr,where="mid",color=LOSS,lw=1.2,label="Loss, flagged segments removed")
    else:
        g,fa=pos_freq(c,x0,x1,isgain); _,fr=pos_freq(c,x0,x1,isgain&~hc.flag)
        _,la=pos_freq(c,x0,x1,isloss); _,lr=pos_freq(c,x0,x1,isloss&~hc.flag)
        a3.fill_between(g,fa,step="mid",color=FLAG,alpha=0.45,lw=0,label="Gain, all segments")
        a3.step(g,la,where="mid",color=FLAG,lw=0.8,ls=":",label="Loss, all segments")
        a3.step(g,fr,where="mid",color=GAIN,lw=1.2,label="Gain, flagged segments removed")
        a3.step(g,lr,where="mid",color=LOSS,lw=1.0,label="Loss, flagged segments removed")
    for a,b in zip(sd[(sd.c==c)&(sd.e>x0)&(sd.s<x1)].s,sd[(sd.c==c)&(sd.e>x0)&(sd.s<x1)].e):
        a3.axvspan(a/1e6,b/1e6,color="#000",alpha=0.07,lw=0)
    a3.set_ylim(0,100); a3.set_ylabel("Patients (%) with the\nalteration at each position",fontsize=6)
    a3.set_xlabel(f"chr{c} position (Mb, hg38)",fontsize=6.5); a3.spines[["top","right"]].set_visible(False)
    a3.grid(axis="y",color="#e5e5e5",lw=0.4); a3.set_axisbelow(True)
    a3.legend(fontsize=5.5,frameon=False,loc="upper center",bbox_to_anchor=(0.5,-0.2),ncol=2)
    for (bx,by,txt) in bands: a3.text(bx,by,txt,fontsize=5.5,ha="center",va="top",bbox=dict(fc="white",ec="#999",lw=0.3,pad=1.5))
    return a3
gB=gs[1].subgridspec(1,2,wspace=0.32)
zoom(gB[0],"13",46_500_000,54_800_000,"13q14 (loss)",["RB1","DLEU2","MIR15A","THSD1"],
     [(48.6,75,"13q14.2 (band)\n381 (42.0%) → 381 (42.0%)"),(53.2,97,"13q14.3 (band)\n843 (92.8%) → 375 (41.3%)")],"loss","B")
zoom(gB[1],"1",142_800_000,151_000_000,"1q21 (gain)",["NOTCH2NLA","SRGAP2B","BCL9","PDE4DIP","MCL1"],
     [(145.4,97,"1q21.1 (band), gain 3 copies\n474 (52.2%) → 161 (17.7%)")],"gain","C")
fig.savefig("Fig_ideograma_artefatos_V20.png",dpi=300,bbox_inches="tight"); fig.savefig("Fig_ideograma_artefatos_V20.pdf",bbox_inches="tight")
