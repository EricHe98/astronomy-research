"""Show both control dates and a real field where the coverage rule vetoed recovery."""
import csv
import json

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Circle
from matplotlib.ticker import PercentFormatter
from matplotlib.lines import Line2D
import numpy as np

from control_measure import GAIA, jobs, cached
from places import HERE
from subtraction import align, difference, HALF, STEP
import pilot_replay as pilot


def worst(rows):
    # Full set of valid crowded controls. Break ties by ledger order.
    row=max((r for r in rows if r["status"]=="ok" and r["crowded"]=="1"),
            key=lambda r:float(r["loss"]))
    key,ep=row["field"],row["date"]
    entries=jobs(key,ep)
    centre=np.array([float(row[k]) for k in ("east","north")])
    stack=[align(*cached(j),GAIA[key])[0] for j in entries]
    on=np.array([j["role"]=="test" for j in entries])
    stack=np.stack([a if a is not None else np.full((2*HALF+1,)*2,np.nan) for a in stack])
    scene=difference(stack,on,~on,np.where(centre>=0,1,-1))
    return row,centre,scene


def pilot_image():
    frames=list(pilot.load("early"))
    stars=pilot.references()
    cube=[]
    for record,*planes in frames:
        record=dict(record,xy=np.mean(record["xy"],axis=0))
        cube.append(align(record,planes,stars)[0])
    c=next(r for r in pilot.cohort() if r["ogle"]==pilot.FIELD[0])
    centre=pilot.POSITIONS[0]
    ph=abs(((np.array([r["hjd"][0] for r,*_ in frames])-float(c["epoch_hjd"]))
            /float(c["period_days"])+.5)%1-.5)
    scene=difference(np.stack(cube),ph<.04,(ph>.15)&(ph<.35),np.where(centre>=0,1,-1))
    record=json.loads((HERE/"pilot_replay.json").read_text())[0]
    assert record["id"].endswith("31706") and record["stages"]==["early"]
    return centre,scene,record


def field(ax,scene,origin,peak,loss=False):
    scale=(HALF+.5)*STEP
    e,n=origin
    x=np.where(scene["valid"],scene["loss"] if loss else scene["high"],np.nan)/peak
    cm=plt.get_cmap("RdBu_r" if loss else "magma").copy()
    cm.set_bad("#afb8c5")
    kwargs=dict(norm=TwoSlopeNorm(vmin=-limit,vcenter=0,vmax=limit)) if loss else dict(vmin=0,vmax=1)
    im=ax.imshow(x,origin="lower",extent=(-scale-e,scale-e,-scale-n,scale-n),
                 interpolation="none",cmap=cm,**kwargs)
    ax.add_patch(Circle((0,0),1.2,fill=False,color="#18b8b1",lw=1.6))
    ax.set(xticks=[1,0,-1],yticks=[-1,0,1],xlim=(1.44,-1.44),ylim=(-1.44,1.44),
           xlabel="East (arcsec)")
    for spine in ax.spines.values():
        spine.set_visible(False)
    return im


if __name__=="__main__":
    with (HERE/"control_windows.csv").open() as f:
        row,centre,scene=worst(list(csv.DictReader(f)))
    early,trial,rec=pilot_image()
    bins=json.loads((HERE/"control_decision.json").read_text())["bins"]
    plt.rcParams.update({"font.size":11,"axes.labelcolor":"#24334b","text.color":"#142744",
                         "axes.edgecolor":"#b4bdcb","xtick.color":"#45556e","ytick.color":"#314564"})
    fig=plt.figure(figsize=(12,9.4),facecolor="white")
    fig.text(.064,.951,"How large a dip can a comparison field produce?",weight="bold",fontsize=20)
    fig.text(.064,.916,"Each point is the 95th percentile of the larger apparent loss or gain relative to the brightest local peak.",fontsize=11.5)
    panels=fig.subplots(1,2,gridspec_kw=dict(left=.145,right=.96,top=.825,bottom=.635,wspace=.30))
    colors=["#146f83","#ad4d15"]
    vals=[v[d] for v in bins.values() for d in ("early","late")]
    xmax=max([.061]+[z for v in vals for z in [v["abs_p95"],*v["block_p95"]] if z is not None])*1.4
    for ax,kind,title in zip(panels,("single","pair"),("No qualifying neighbour","Resolved neighbour")):
        ax.set_title(title,loc="left",fontsize=13,weight="bold",pad=12)
        ax.set(yticks=[2,1,0],yticklabels=["8 to <20","20 to <50","50 to <150"],ylim=(-.5,2.5),xlim=(0,xmax))
        ax.xaxis.set_major_formatter(PercentFormatter(1,decimals=0))
        ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5))
        ax.grid(axis="x",color="#e6edf3")
        ax.axvline(.05,color="#414d5c",ls="--",lw=1.4)
        ax.spines[["right","left","top"]].set_visible(False)
        ax.tick_params(axis="y",length=0)
        for y,b in zip((2,1,0),("faint","middle","bright")):
            for dy,d,color in zip((.18,-.18),("early","late"),colors):
                v=bins[b+"_"+kind][d]
                q=v["abs_p95"]
                low,high=v["block_p95"]
                if q is None:
                    ax.text(.008,y+dy,"no windows",color=color,va="center",fontsize=9)
                    continue
                if low is not None:
                    ax.plot([low,high],[y+dy]*2,lw=2,c=color)
                    ax.plot([low,high],[y+dy]*2,marker="|",ms=7,c=color)
                ax.plot(q,y+dy,"o",ms=7,mec=color,mfc=color if v["tests"][0]["enough"] else "white")
                ax.text(max(q,high or 0)+.024*xmax,y+dy,f'n={v["n"]}',color=color,va="center",fontsize=9,
                        bbox=dict(facecolor="white",edgecolor="none",pad=.35))
    panels[0].set_ylabel("Baseline peak (DN/s)")
    fig.legend(handles=[Line2D([0],[0],color=c,marker="o",label=l) for c,l in
               zip(colors,["17 November","29–30 November"])]+[
               Line2D([0],[0],color="#414d5c",ls="--",label="5% screen"),
               Line2D([0],[0],color="#414d5c",marker="o",ls="",mfc="white",label="Too few windows or fields")],
               loc="center",bbox_to_anchor=(.5,.563),ncol=4,frameon=False,fontsize=10.5)
    fig.text(.064,.515,"Bars span the central 95% of whole-field resamples where available. Counts are windows, which can overlap.",fontsize=10.4)
    axes=fig.subplots(1,3,gridspec_kw=dict(left=.073,right=.963,top=.425,bottom=.155,wspace=.205))
    limit=max(.05,np.ceil(100*float(row["absolute"]))/100)
    peak=float(row["peak"])
    img=field(axes[0],scene,centre,peak)
    diff=field(axes[1],scene,centre,peak,True)
    field(axes[2],trial,early,rec["peak"])
    date="17 Nov" if row["date"]=="early" else "29–30 Nov"
    for ax,t in zip(axes,[f'Control {row["field"]} · {date}',f'Largest crowded dip · {float(row["loss"]):.1%}',"31706 · rejected on 17 Nov"]):
        ax.set_title(t,fontsize=11.5,weight="bold",pad=10)
    for i,ax in enumerate(axes[:2]):
        coord=np.array([float(row["loss_"+c]) for c in "en"])-centre
        ax.scatter(*coord,s=116,facecolors="none",edgecolors="#00ddfa" if i==0 else "#162743",lw=1.5)
    axes[0].set_ylabel("North (arcsec)")
    for check in rec["checks"]:
        if not check["passes"]:
            axes[2].scatter(*check["offset"],s=155,marker="s",lw=1.8,edgecolors="#00ddfa",facecolors="none")
    fig.text(.064,.073,"Left and right show baseline light on the same relative scale (black to yellow). Grey pixels lack coverage. The square marks a vetoed peak.",fontsize=9.8)
    fig.text(.064,.045,f'Middle shows gains (blue) and losses (red) up to ±{limit:.0%} of the local peak. Small circles locate the same loss. Teal outlines the 1.2″ search.',fontsize=9.8)
    fig.text(.064,.016,"Roman WFI F146   /   Program 1018   /   OGLE positions and Gaia DR3 registration   /   Comparison windows may contain real variables.",fontsize=9,color="#57667c")
    fig.savefig(HERE/"controls.png",dpi=175)
    print(row["field"],row["centre"],row["date"],row["loss"],row["gain"],row["loss_displaced"])
