"""Show every held-out positional check and the measured rim of a masked star."""
from matplotlib.patches import Circle
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from census import HERE
from detect import read
from figures import roman,INK,TEAL,RED,LIGHT


def evidence():
    a=read("masks").query("matched").copy()
    a["bad"]=a["mask"].eq(True)
    u=a[a.held]
    w=u[u.bad].nlargest(1,"error").iloc[0]
    fig=plt.figure(figsize=(12,6.7))
    fig.text(.044,.92,"Two pictures can agree on the wrong position",weight="bold",fontsize=20)
    fig.text(.044,.86,"Held-out fields. The most displaced masked match is shown at right. Both views are 6.8 arcseconds across.",fontsize=11)
    ax=fig.add_axes([.09,.235,.39,.55])
    for bad,color in [(False,TEAL),(True,RED)]:
        t=u[u.bad==bad]
        ax.scatter(t.gmag,t.error*1000,s=38,c=color,edgecolors="white",linewidth=.5,
            label=("Masked core" if bad else "Clear core")+f"  ({len(t)} pairs)",zorder=3)
    ax.axhline(100,color="#64788a",ls="--",lw=1)
    ax.set(xlabel="Gaia G magnitude of the neighbour",ylabel="Distance from Gaia prediction (mas)",
           ylim=(-14,max(300,1000*u.error.max()+40)))
    ax.grid(color=LIGHT,lw=.7)
    ax.legend(loc="upper right",fontsize=9,frameon=True,edgecolor="white",framealpha=.92)
    ax.set_axisbelow(True)
    if pd.notna(w.gmag):
        ax.scatter([w.gmag],[w.error*1e3],s=110,fc="none",ec=INK,lw=1.25,zorder=4)
    for i,f in enumerate([w.files.split("+")[0],w.files.split("+")[-1]]):
        v,date=roman(w.kepid,f)
        loc=fig.add_axes([.52+.226*i,.355,.218,.39])
        cm=plt.colormaps["magma"].copy()
        cm.set_bad("#7c8893")
        loc.imshow(v,cmap=cm,origin="lower",extent=[3.4,-3.4,-3.4,3.4],vmin=-.22,vmax=5.6,interpolation="nearest")
        loc.set(xticks=[],yticks=[],title=f.split("_")[2].upper()+"   "+date)
        loc.plot(w.pred_e,w.pred_n,"+",ms=15,c="#58fff0",mew=1.9)
        loc.add_patch(Circle((w.east,w.north),.18,fill=False,ec="white",lw=1.5))
        loc.plot([2.95,1.95],[-2.93,-2.93],lw=2,color="white")
        loc.text(2.45,-2.63,"1″",ha="center",fontsize=9,color="white")
    fig.text(.52,.29,f"KIC {w.kepid}    •    {w.error*1000:.0f} mas from Gaia    •    {w.span*1000:.0f} mas repeat span",weight="bold",fontsize=11)
    fig.text(.52,.235,"Cyan cross marks Gaia. White ring marks the mean fitted peak.",fontsize=10)
    fig.text(.52,.193,"Grey pixels were excluded. North is up and east is left.",fontsize=10)
    missing=int(u.gmag.isna().sum())
    fig.text(.044,.080,"Each point is a matched pair with a published G magnitude. A milliarcsecond (mas) is 0.001″. The dashed line marks 100 mas.",fontsize=9.5)
    fig.text(.044,.044,f"{len(u)} of {len(read('masks').query('held'))} pairs matched within 0.5″. {missing} matches lack G. Brightness, saturation and position errors are related.",fontsize=9.5)
    fig.savefig(HERE/"mask_check.png",dpi=155)
    plt.close(fig)


if __name__=="__main__":
    evidence()
