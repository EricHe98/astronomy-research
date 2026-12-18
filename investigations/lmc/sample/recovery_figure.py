"""Plot conditional recovery and identify the missed locations in the same experiment."""
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np

from audit import HERE, read, rows
from thresholds import unique, SETTINGS


if __name__=="__main__":
    data=rows("recovery")
    summary=read("recovery")
    fig=plt.figure(figsize=(11.8,5.6),facecolor="white")
    plt.rcParams.update({"font.size":11,"text.color":"#182e44","axes.labelcolor":"#1c324c",
                         "xtick.color":"#3d5066","ytick.color":"#3d5066","axes.edgecolor":"#bbc6d0"})
    fig.text(.06,.91,"The same eclipse is easier to catch on the brighter star",fontsize=19,weight="bold")
    fig.text(.06,.844,"Artificial losses in 12 real pairs across eight fields. Each case must pass on both dates with both background choices.",fontsize=11)
    a,b=fig.subplots(1,2,gridspec_kw=dict(left=.102,right=.963,top=.7,bottom=.23,wspace=.30))
    blue,orange="#006f7d","#ae4b16"
    for ax in [a,b]:
        ax.grid(axis="y",color="#e0e9ef")
        ax.spines[["top","right","left"]].set_visible(False)
        ax.tick_params(axis="y",length=0)
        ax.xaxis.set_major_formatter(PercentFormatter(1,decimals=0))
        ax.set_axisbelow(True)
    a.set_title("Which star did we make dim?",loc="left",pad=13,weight="bold")
    depths=[.15,.28,.40,.56]
    a.set(xlim=(.085,.63),xticks=depths,ylim=(-.10,1.18),yticks=[0,.25,.50,.75,1.],
          xlabel="Loss imposed on that star",ylabel="Fraction recovered")
    a.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    for key,label,dx,color,marker in [("bright","Brighter",-.011,blue,"o"),("alternative","Fainter",.011,orange,"s")]:
        for j,depth in enumerate(depths):
            stat=summary["trials"][f"{key}_{depth:.2f}"]
            v=stat["distinct"]
            y=v["correct"]/v["n"]
            vals=[k["correct"]/k["n"] for k in stat["omit_field"].values()]
            x=depth+dx
            a.errorbar(x,y,yerr=[[y-min(vals)],[max(vals)-y]],fmt=marker,ms=7,lw=2,color=color,
                       capsize=4,label=label if j==0 else None)
            below = key=="alternative" and y>.9
            a.annotate(str(v["correct"])+"/12",(x,min(vals) if below else max(vals)),
                       xytext=(0,-18 if below else 9),textcoords="offset points",ha="center",color=color,fontsize=9)
    a.legend(loc="center left",bbox_to_anchor=(-.035,.625),frameon=False,fontsize=10)
    b.set_title("Why nine fainter stars failed at 28%",loc="left",pad=13,weight="bold")
    b.set(xlim=(.18,.67),ylim=(0,7.85),xticks=[.2,.3,.4,.5,.6],yticks=[0,1,2,3,4,5,6,7],
          xlabel="Fainter peak as a share of the brighter peak",ylabel="Weakest loss / control scale")
    for val,txt,style in [(5,"Original cut","--"),(3,"Looser check",":")]:
        b.axhline(val,color="#49576f",ls=style)
        b.text(.658,val+.18,txt,ha="right",fontsize=9.5,color="#43546c")
    for r in unique(data,"alternative",.28):
        strength=min(float(r[t+"_fraction"])*5/summary["cutoffs"][t.split("_")[0]] for t in SETTINGS)
        b.scatter(float(r["ratio"]),strength,marker="s",s=54,
                  facecolor=orange if r["outcome"]=="alternative" else "white",edgecolor=orange,linewidth=1.55,zorder=5)
    fig.text(.061,.088,"Bars show the range after omitting each field in turn. In the right panel, open squares failed the original cut. The looser cut is exploratory.",fontsize=10)
    fig.text(.061,.036,"Roman WFI F146  /  Comparison fields only  /  Relative peak brightness includes blended light. These trials cannot give a sky frequency.",fontsize=9.5,color="#49576f")
    fig.savefig(HERE/"recovery.png",dpi=160)
