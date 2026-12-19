"""Show the main timing ambiguity in the original data and map the variable light."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import AsinhNorm
from physical import extract
from historical import base
from clockfit import fit,solve,SID,pair
from modes import epochs
from align import path
from images import LEAD
from windows import *

INK="#192838"
BLUE="#006778"
OCHRE="#b24a14"
MUTED="#485b69"
plt.rcParams.update({"font.size":10,"axes.titleweight":"bold","axes.spines.top":False,
                    "axes.spines.right":False,"axes.labelcolor":INK,"axes.titlecolor":INK,
                    "text.color":INK,"xtick.color":MUTED,"ytick.color":MUTED,
                    "font.family":"DejaVu Sans","savefig.facecolor":"white"})


def points(name):
    t,y,e,(f,g)=extract(name)
    if name.startswith("OGLE"):
        x,w,b,r=base(t,y,e,f,g)
        z=t-7000
        groups=[epochs(t)]
    else:
        z=t-t[0]
        x,b,w,r=fit(z,y,e,f,g)
        groups=[np.floor(z*48),np.floor(z*12)]
        if name=="late":
            groups.append(np.arange(len(t))//108)
    # Same first clock and nuisance basis in both fits. For plotting only, use the
    # common harmonic model for both optical surveys and the actual HJD in Roman.
    h=x[:,:-2]
    pulse=-b[-2:]
    magnitude=-(y-h@b[:-2])
    errors=w@r**2
    null=w@(y-h@solve(h,y,w))**2
    rivals=[]
    for k in [-2,-1,1,2]:
        right=pair(z,g+k*SID)
        d=np.column_stack([h,right])
        c=solve(d,y,w)
        gain=null-w@(y-d@c)**2
        rivals.append((gain/(null-errors),k,-right@c[-2:]))
    ratio,k,alt=max(rivals)
    phase=(z*g-np.arctan2(pulse[1],pulse[0])/(2*np.pi))%1
    rows=[]
    for j in range(12):
        p=(phase>=j/12)&(phase<(j+1)/12)
        avg=lambda a,s:np.average(a[s],weights=w[s])
        if not p.any():
            continue
        d=magnitude[p]
        a=avg(magnitude,p)
        err=[np.std(d,ddof=1)/np.sqrt(len(d))] if len(d)>1 else []
        for v in groups:
            lab=np.unique(v)
            if min((p&(v!=i)).sum() for i in lab)==0:
                continue
            leave=[avg(magnitude,p&(v!=i)) for i in lab]
            err.append(np.std(leave)*np.sqrt(len(lab)-1))
        if not name.startswith("OGLE"):
            err.append(.004)
        rows.append(dict(data=name,bin=j,n=p.sum(),phase=avg(phase,p),value=a,
                         error=max(err,default=np.nan),alternative=avg(alt,p),
                         primary_prediction=avg(x[:,-2:]@pulse,p),alias=k,relative=ratio,
                         amplitude=np.linalg.norm(pulse)))
    return pd.DataFrame(rows)


def draw():
    q=pd.concat([points(a) for a in ["OGLE-II","OGLE-IV","late"]])
    save(q,"folds")
    print(q.groupby("data")[["alias","relative","amplitude"]].first())
    fig=plt.figure(figsize=(13,9.8),dpi=165)
    gs=fig.add_gridspec(2,3,left=.075,right=.96,top=.814,bottom=.121,hspace=.45,wspace=.22,
                        height_ratios=[.88,1.08])
    fig.text(.074,.954,"Two rhythms in the same star? The location is inconclusive",fontsize=21,weight="bold")
    fig.text(.075,.914,"The main 2.73-hour pulse is removed. Each point averages observations at the same part of a 2.11-hour cycle.",fontsize=11)
    fig.legend([Line2D([],[],marker="o",color=INK,ls="none",ms=5),Line2D([],[],color=BLUE,lw=2),
                Line2D([],[],color=OCHRE,lw=1.8,ls="--")],
               ["Observed brightness change","2.11-hour fit","Best daily alternative at those observation times"],
               ncol=3,frameon=False,loc="upper left",bbox_to_anchor=(.069,.897))
    for j,(tag,title) in enumerate([("OGLE-II","OGLE-II   ·   1997–2000"),("OGLE-IV","OGLE-IV   ·   2010–2020"),
                                   ("late","Roman   ·   29–30 Nov 2026")]):
        ax=fig.add_subplot(gs[0,j])
        p=q[q.data==tag]
        ph=np.linspace(0,1,120)
        ax.axhline(0,lw=.8,color="#afbbc2")
        ax.plot(ph,1000*p.amplitude.iloc[0]*np.cos(ph*2*np.pi),color=BLUE,lw=2.3)
        ax.plot(p.phase,p.alternative*1000,"--",color=OCHRE,lw=1.9)
        ax.errorbar(p.phase,p.value*1000,p.error*1000,fmt="o",ms=4,color=INK,capsize=2,elinewidth=1.2)
        ax.set_title(title,loc="left",pad=9,fontsize=11)
        ax.set_xlim(0,1)
        extent=max(150,25*np.ceil(np.nanmax((abs(q.value)+q.error)*1000)/25))
        ax.set_ylim(-extent,extent)
        ax.set_xticks([0,.25,.5,.75,1])
        if j==0:
            ax.set_ylabel("Brighter ↑  (millimagnitudes)",fontsize=10)
        else:
            ax.tick_params(labelleft=False)
        ax.set_xlabel("Fraction of a cycle")
        print(tag,extent,p.n.sum())
    m=np.load(C/"maps-late.npz")
    u=read("locations_late")
    a=u[u.model=="field"]
    origin=a.iloc[0]
    images=[m["field_image"]]+[np.where(np.isfinite(m["field"][k]),m["field"][k+1],np.nan)
                               for k in (0,2)]
    mx=max(np.nanmax(abs(v)) for v in images[1:])
    radius=float(m["N"].max())+.105/2
    for j,(v,title) in enumerate(zip(images,["Roman field","Light at 2.73 hours","Light at 2.11 hours"])):
        ax=fig.add_subplot(gs[1,j])
        opts=(dict(cmap="magma",norm=AsinhNorm(linear_width=1.8,vmin=0,vmax=np.nanmax(v))) if not j
              else dict(cmap=matplotlib.colormaps["RdBu_r"].with_extremes(bad="#8998a2"),vmin=-mx,vmax=mx))
        ax.imshow(v,origin="lower",interpolation="nearest",extent=(radius,-radius,-radius,radius),**opts)
        ax.set(xlim=(1.55,-1.55),ylim=(-1.55,1.55),xticks=[1,0,-1],yticks=[-1,0,1])
        ax.set_title(title,loc="left",fontsize=11,pad=8)
        ax.set_xlabel("East offset (arcsec)")
        ax.add_patch(plt.Circle((origin.anchor_e,origin.anchor_n),.19,fill=False,color="#53ebda" if j==0 else INK,lw=1.2))
        if not j:
            ax.set_ylabel("North offset (arcsec)")
            for name,xy,at in [("Target",(origin.anchor_e,origin.anchor_n+.2),(1.32,.93)),
                               ("Bright neighbour",(-.10,-.84),(1.34,-1.3))]:
                ax.annotate(name,xy,at,color="white",size=9,weight="bold",
                            arrowprops=dict(arrowstyle="-",color="white",lw=1.2))
        else:
            ax.tick_params(labelleft=False)
            peak=a.iloc[j-1]
            ax.plot(peak.east,peak.north,"+",c="black",ms=8,mew=1.3)
    fig.text(.075,.059,"Centred separately in each survey. Error bars include season or time-block scatter. A point above zero means brighter than the main pulse predicts.",size=9.3)
    fig.text(.075,.033,"The circles mark the target. The two full-visit maps share a scale. Grey hides the neighbour’s core. One time-block omission moved the peak to its edge.",size=9.3)
    fig.savefig(HERE/"two-clocks.png")
    plt.close(fig)


if __name__=="__main__":
    draw()
