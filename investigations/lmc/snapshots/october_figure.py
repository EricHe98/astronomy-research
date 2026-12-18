"""Compare the full October distribution with its centre. Never drop points from the score."""
import json

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np
import pandas as pd

from census import HERE
from field_figure import BLUE,INK,ORANGE


def block_bins(v):
    out=[]
    rng=np.random.default_rng(1729)
    # Display bins chosen for similar counts, not used in fitting or acceptance.
    for j,d in v.groupby(pd.qcut(v.prediction,7,labels=False)):
        w=d.assign(n=1).groupby("det18")[["observed","n"]].sum()
        k=len(w)
        draw=rng.multinomial(k,np.full(k,1/k),size=3000)@w.to_numpy()
        means=draw[:,0]/draw[:,1]
        out.append(dict(bin=j,n=len(d),blocks=k,x=d.prediction.mean(),y=d.observed.mean(),
                        lo=np.quantile(means,.025),hi=np.quantile(means,.975)))
    return pd.DataFrame(out)


def style(a):
    a.tick_params(labelsize=10,colors=INK,length=0,pad=6)
    a.grid(axis="y",color="#e0e7eb",alpha=.9)
    a.set_axisbelow(True)
    for spine in a.spines.values():
        spine.set_visible(False)


def main():
    tab=pd.read_csv(HERE/"october_ledger.csv")
    v=tab[(tab.group=="primary")&(tab.status=="usable")].copy()
    v["observed"]=v.delta-v.offset
    bins=block_bins(v)
    bins.to_csv(HERE/"display_bins.csv",float_format="%.8g",index=False,lineterminator="\n")
    extreme=v.loc[(v.observed-v.prediction).abs().idxmax()]
    assert extreme.ogle.endswith("12302")
    fig=plt.figure(figsize=(12,6.85))
    fig.text(.065,.92,"Large errors erase the benefit of the pulse clock in October",size=18.5,color=INK,weight="bold")
    fig.text(.065,.861,"18–24 October   /   188 stars   /   Positive values mean the star looked fainter on the second date.",
             size=11.5,color="#435d71")
    axes=[fig.add_axes([.087,.236,.345,.502]),fig.add_axes([.558,.236,.402,.502])]
    for k,a in enumerate(axes):
        style(a)
        a.set_xlim(-.35,.35)
        a.set_xticks([-.3,-.15,0,.15,.3])
        a.set_ylim((-.63,4.73) if k==0 else (-.52,1.10))
        a.set_xlabel("Predicted change (mag)",size=11,color=INK,labelpad=8)
        a.set_ylabel("Observed change (mag)",size=11,color=INK,labelpad=6)
        a.axhline(0,ls=(0,(4,3)),lw=1.5,color=INK)
        a.plot([v.prediction.min(),v.prediction.max()],[v.prediction.min(),v.prediction.max()],color=BLUE,lw=2)
        a.scatter(v.prediction,v.observed,s=17,color="#7996aa",alpha=.65,edgecolors="none")
        if not k:
            a.set_title("All measured changes",loc="left",color=INK,fontsize=13,weight="bold",pad=10)
            a.scatter(extreme.prediction,extreme.observed,s=56,zorder=5,c=INK)
            a.annotate("Star 12302",xy=(extreme.prediction,extreme.observed),
                       xytext=(10,-4),textcoords="offset points",color=INK,fontsize=10,weight="bold")
        else:
            outside=sum((v.observed<-.52)|(v.observed>1.10))
            a.set_title(f"Central range  ·  {outside} points beyond this view",loc="left",color=INK,fontsize=13,
                        weight="bold",pad=10)
            a.errorbar(bins.x,bins.y,yerr=[bins.y-bins.lo,bins.hi-bins.y],fmt="o",color=ORANGE,
                       capsize=4,ms=5,lw=1.6,zorder=5)
    fig.text(.065,.092,"Blue line",size=10.5,color=BLUE,weight="bold")
    fig.text(.139,.092,"perfect prediction",size=10.5,color=INK)
    fig.text(.316,.092,"Dashed line",size=10.5,color=INK,weight="bold")
    fig.text(.419,.092,"no change",size=10.5,color=INK)
    fig.text(.56,.092,"Orange points",size=10.5,color=ORANGE,weight="bold")
    fig.text(.679,.092,"bin means with 95% detector intervals",size=10.5,color=INK)
    fig.text(.065,.043,"Local field offsets removed. The full-sample rms error stayed near 0.65 mag with or without the prediction.",
             color="#435d71",size=10.5)
    fig.savefig(HERE/"october.png",dpi=140)
    plt.close(fig)


if __name__=="__main__":
    main()
