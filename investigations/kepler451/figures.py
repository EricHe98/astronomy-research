"""Figures from the released numerical tables, plus two real WFI cutouts."""
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle
from preflight import HERE,STAR,CACHE,save
from budget import data

ink="#142e43"
blue="#176e9a"
gold="#b05524"
teal="#087264"
grey="#596e7b"
shade="#e9eef1"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10.5,"text.color":ink,
                     "axes.labelcolor":ink,"axes.titlecolor":ink,"axes.edgecolor":"#aebac2",
                     "xtick.color":grey,"ytick.color":grey,"axes.spines.top":False,
                     "axes.spines.right":False,"axes.titleweight":"bold","axes.titlelocation":"left"})


def title(f,heading,sub):
    f.text(.06,.95,heading,weight="bold",fontsize=20,va="top")
    f.text(.06,.886,sub,color=grey,fontsize=11.8,va="top")


def binned(b):
    z=data(b)
    z=z.assign(bin=6*(z.phase>.5).astype(int)+np.floor(((z.phase%.5)-.055)/.39*6).astype(int))
    ix=z.season.unique()
    rng=np.random.default_rng(85)
    count=rng.multinomial(len(ix),np.ones(len(ix))/len(ix),size=6000)
    rows=[]
    for k,d in z.groupby("bin"):
        df=d.groupby("season").flux.agg(["sum","count"]).reindex(ix,fill_value=0)
        n=count@df["count"].values
        draws=(count@df["sum"].values)[n>0]/n[n>0]
        p=np.quantile(draws,[.025,.975])
        rows.append(dict(band=b,bin=k,phase=d.phase.mean(),seasons=d.season.nunique(),n=len(d),
                         flux=d.flux.mean(),lo=p[0],hi=p[1]))
    return pd.DataFrame(rows)


def light():
    f,axes=plt.subplots(1,2,figsize=(12.8,6.4),sharey=True)
    f.subplots_adjust(left=.081,right=.97,bottom=.27,top=.74,wspace=.09)
    title(f,"Kepler-451 brightens when we see the heated face",
          "Probable infrared heating signal   /   NEOWISE data from 2014–2024 on the published 3.02-hour orbit")
    budget=json.loads((HERE/"budget.json").read_text())
    preds=pd.read_csv(HERE/"predictions.csv")
    bins=[]
    for ax,b,lab in zip(axes,["w1","w2"],["W1  ·  3.4 µm","W2  ·  4.6 µm"]):
        t=binned(b)
        bins.append(t)
        z=data(b)
        amp=budget[b]["amplitude"]
        mean=z.flux.mean()/(1+amp*z.x.mean())
        y=(t.flux/mean-1)*100
        err=100*np.array([t.flux-t.lo,t.hi-t.flux])/mean
        ax.axhline(0,color=grey,lw=1.2,ls=":")
        ax.grid(axis="y",alpha=.17)
        for j,k in [(0,.055),(.445,.555),(.945,1)]:
            ax.axvspan(j,k,color=shade,zorder=-4)
        for a,c in [(.055,.445),(.555,.945)]:
            p=np.linspace(a,c,150)
            x=-50*np.cos(2*np.pi*p)
            lo,hi=budget[b]["working_range"]
            ax.fill_between(p,x*lo,x*hi,color=blue,alpha=.13,lw=0)
            ax.plot(p,x*amp,color=blue,lw=2.5)
            for h,col,ls in [(.15,gold,"--"),(1,teal,"-.")]:
                value=preds.loc[(preds.band==b.upper())&(preds.fraction==h),"full_fractional_range"].iloc[0]
                ax.plot(p,x*value,color=col,ls=ls,lw=1.7)
        ax.errorbar(t.phase,y,yerr=err,fmt="o",ms=5.6,mec="white",mew=.8,color=ink,capsize=2.4,lw=1.45)
        ax.set(xlim=(0,1),ylim=(-19.5,19.5),xticks=[0,.25,.5,.75,1],yticks=[-15,-10,-5,0,5,10,15])
        ax.set_title(lab+"     /     "+str(len(z))+" exposures",fontsize=12,pad=10)
        ax.set_xlabel("Fraction of an orbit since primary eclipse",labelpad=8)
    axes[0].set_ylabel("Flux relative to fitted midpoint (%)",labelpad=8)
    key=[Line2D([],[],color=ink,marker="o",ls="none",label="Binned flux"),
         Line2D([],[],color=blue,lw=2.5,label="Fitted variation"),
         Line2D([],[],color=teal,ls="-.",lw=2,label="Strong heating example"),
         Line2D([],[],color=gold,ls="--",lw=2,label="Weak heating example"),
         Line2D([],[],color=grey,ls=":",lw=1.5,label="Constant")]
    f.legend(handles=key,loc="lower center",frameon=False,ncol=5,bbox_to_anchor=(.5,.085),fontsize=10.6)
    f.text(.5,.048,"Grey bands exclude eclipses. Bars show 95% season resampling. Blue shading includes control and method sensitivity.",
           ha="center",color=grey,fontsize=10.3)
    save(pd.concat(bins),"phase_bins")
    f.savefig(HERE/"light.png",dpi=180)
    plt.close(f)


def image_panel(ax,a,q,limits):
    show=np.arcsinh((a-1.55)/.8)
    ax.imshow(show,origin="lower",cmap="magma",interpolation="nearest",vmin=limits[0],vmax=limits[1])
    ax.set_xticks([])
    ax.set_yticks([])


def masks():
    f=plt.figure(figsize=(13.4,7.1))
    title(f,"Roman resolves the neighbour but loses the comparison",
          "The target fell on a damaged patch of detector 7. Applying the same pattern to other stars made them look variable.")
    grid=f.add_gridspec(1,3,width_ratios=[1,1,1.13],left=.048,right=.972,top=.759,bottom=.25,wspace=.24)
    ax,mid,right=[f.add_subplot(grid[j]) for j in range(3)]
    with np.load(CACHE/"field.npz") as g:
        a,q,x,y=[g[k] for k in ["data","dq","x","y"]]
    image_panel(ax,a,q,(-1,4.7))
    ax.set_title("A    The actual field",pad=12,fontsize=12)
    for i,name in enumerate(["Binary","Neighbour"]):
        ax.add_patch(Circle((x[i],y[i]),12,fill=False,edgecolor="white",lw=1.1))
        ax.text(x[i],y[i]+(18 if i else -17),name,ha="center",va="bottom" if i else "top",color="white",fontsize=10)
    ax.plot([12,39.27],[12,12],color="white",lw=2)
    ax.text(25,17,"3″",color="white",ha="center")
    i,j=int(round(x[0])),int(round(y[0]))
    a=a[j-19:j+20,i-19:i+20]
    q=q[j-19:j+20,i-19:i+20]
    image_panel(mid,a,q,(-1,4.7))
    overlay=np.zeros((*q.shape,4))
    overlay[(q&3)>0]=[.16,.85,.88,.95]
    mid.imshow(overlay,origin="lower",interpolation="nearest")
    for r in [5,10]:
        mid.add_patch(Circle((19+x[0]-i,19+y[0]-j),r,edgecolor="white",fill=False,lw=1.25))
    mid.set_title("B    Pixels we lost",pad=12,fontsize=12)
    mid.text(.05,.05,"Cyan = excluded",transform=mid.transAxes,color="white",bbox=dict(facecolor=ink,alpha=.85,edgecolor="none",pad=3))
    v=pd.read_csv(HERE/"F158_slopes.csv",dtype={"source":str})
    v=v[v.ring==5].pivot(index="source",values="amplitude",columns="test").sort_values("F184")
    for k,row in enumerate(v.itertuples()):
        col=gold if k==0 else "#c5cdd2"
        right.plot([0,1],np.array([row.ordinary,row.F184])*100,color=col,lw=2 if k==0 else 1)
    for j,label,col in [(0,"ordinary",blue),(1,"F184",gold)]:
        right.scatter(np.full(len(v),j),v[label]*100,color=col,s=27,edgecolor="white",lw=.6,zorder=3)
    right.axhline(0,color=grey,ls=":")
    right.set_xticks([0,1],["Ordinary","Copied mask"])
    right.set(xlim=(-.35,1.37),ylim=(-5.8,3),ylabel="Apparent full range (percentage points)")
    right.set_title("C    The control test fails",pad=12,fontsize=12)
    right.grid(axis="y",alpha=.2)
    right.set_box_aspect(1)
    f.text(.05,.164,"A–B   F213, visit 4. In B, the white rings mark the measurement area. The saturated core is excluded.",fontsize=10.8)
    f.text(.05,.114,"C   Each line follows one F158 comparison after copying the F184 mask. One of 17 lost a visit. All 16 retained slopes were negative.",fontsize=10.8)
    f.text(.05,.062,"The orange line marks the largest masked error (−4.86 points). The test stopped before F158 target photometry.",color=grey,fontsize=10.5)
    f.savefig(HERE/"masks.png",dpi=175)
    plt.close(f)


def location():
    f=plt.figure(figsize=(12.9,6.8))
    title(f,"Can the star next door explain the changing light?",
          "The small circle misses the bright neighbour. It still includes a second, fainter peak seen in both Roman filters.")
    grid=f.add_gridspec(1,2,width_ratios=[1,1.28],left=.04,right=.964,top=.78,bottom=.204,wspace=.27)
    left,right=[f.add_subplot(grid[j]) for j in range(2)]
    # Large circle runs beyond the WFI context stamp. Keep those pixels visibly blank.
    with np.load(CACHE/"field.npz") as g:
        a,q,x,y=[g[k] for k in ["data","dq","x","y"]]
    image_panel(left,a,q,(-1,4.7))
    left.set_facecolor("#384352")
    left.set(xlim=(x[0]-108,x[0]+108),ylim=(y[0]-108,y[0]+108))
    for r,label,col in [(100,"11″", "white"),(50,"5.5″","#61e3f7")]:
        left.add_patch(Circle((x[0],y[0]),r,fill=False,edgecolor=col,lw=1.45,ls="--" if r==100 else "-"))
        left.text(x[0]-r+6,y[0]-4,label,color=col,weight="bold",fontsize=10)
    for u,v,label,dx,dy in [(x[0],y[0],"Binary",0,-21),(x[1],y[1],"7.0″",-28,10),(109,84,"4.4″",29,-10)]:
        left.annotate(label,(u,v),xytext=(u+dx,v+dy),color="white",ha="center",fontsize=10,
            arrowprops=dict(arrowstyle="-",color="white",shrinkB=4))
    left.set_title("A    WISE apertures on the Roman image",pad=12,fontsize=11.5)
    t=pd.read_csv(HERE/"growth.csv",dtype={"source":str})
    groups=[("w1","allow_neighbour","W1   •   No bad pixels"),("w1","allow_bad","W1   •   Broader cut"),
            ("w1","scan1","W1   •   Scan +"),("w1","scan-1","W1   •   Scan −"),
            ("w2","allow_neighbour","W2   •   No bad pixels"),("w2","allow_bad","W2   •   Broader cut")]
    right.axvline(0,lw=1.5,ls="--",color=grey)
    for j,(b,test,_) in enumerate(groups):
        q=t[(t.band==b)&(t.variant==test)]
        row=q[q.source==STAR].iloc[0]
        d=100*row.margin_norm
        err=100*np.array([[row.margin-row.margin_lo],[row.margin_hi-row.margin]])/row.mean_profile
        if test.startswith("scan"):
            q=t[(t.band==b)&(t.variant=="allow_bad")]
        c=q[(q.source!=STAR)&(q.epochs>=10)].margin_norm.abs()
        if len(c):
            u=100*c.quantile(.95)
            right.barh(j,2*u,left=-u,height=.58,color="#d6e0e6")
        right.errorbar(d,j,xerr=err,fmt="o",color=blue if b=="w1" else gold,ms=7,capsize=3,lw=2)
    right.set_yticks(range(len(groups)),[g[2] for g in groups],fontsize=9.4)
    right.set_xlim(-5.7,5.7)
    right.set_ylim(5.6,-.7)
    right.set_xlabel("Small aperture minus half the large one\n(% of mean profile flux)",labelpad=8)
    right.set_title("B    Excess changing light near the centre",pad=12,fontsize=11.5)
    f.text(.055,.083,"An ideal circular image of the 7″ neighbour would give zero or less. Bars show 95% season intervals. Grey shows the control floor.",fontsize=10.4)
    f.text(.055,.035,"Scan splits use the full broader-cut control floor. W2 has too few clean seasons for that comparison. Grey outside the photo is unobserved here.",color=grey,fontsize=9.9)
    f.savefig(HERE/"location.png",dpi=175)
    plt.close(f)


if __name__=="__main__":
    light()
    masks()
    location()
