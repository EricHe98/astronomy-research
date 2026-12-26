"""Common-scale paired observations, missed predictions and the most severe scan failures."""
import json
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from basics import read,save,HERE,basis,QUAD
from figures import plt,write,INK,MUTE,BLUE,RED,TEAL,PALE,COLORS
from gaia_download import data
from gaia_fit import coeff
from gaia_test import prepare

ORDER=("unequal","intermediate","similar")


def legend(f,y):
    f.legend(handles=[Line2D([],[],color=c,marker=m,lw=1.4,ms=5,ls=s,label=t)
              for c,m,s,t in [(BLUE,"o","--","Blue  ·  BP"),(RED,"^","-","Red  ·  RP")]],
              frameon=False,loc="upper left",bbox_to_anchor=(.058,y),ncol=2,handlelength=3)


def examples(f,d,x):
    for j,k in enumerate((5022908,5878081)):
        a=x.loc[k]
        v=d[d.source_id==str(x.at[k,"dr4"])]
        ax=f.add_axes([.089+.477*j,.514,.389,.235])
        for band,col,style,sym in (("bp",BLUE,"--","o"),("rp",RED,"-","^")):
            p=((v[band+"_tdb"].to_numpy()-a.anchor)*a.frequency+.25)%1-.25
            y=v[band+"_flux"].to_numpy()
            c,_=coeff(p,y,4)
            base=c[0]+np.mean(basis(QUAD[2:],4)@c[1:])
            scale=base*np.mean([a[band[0]+"1"],a[band[0]+"2"]])
            u=np.linspace(-.25,.75,512)
            loss=(base-y)/scale
            ax.scatter(p,loss,s=16,c=col,marker=sym,alpha=.61,edgecolor="white",linewidth=.35)
            ax.plot(u,(base-c[0]-basis(u,4)@c[1:])/scale,color=col,ls=style,lw=1.9)
            assert min(loss)>-1.5 and max(loss)<1.85
        ax.set_title(f"KIC {k}  ·  {int(a.n)} scans",loc="left",fontsize=12.5)
        ax.set(xlim=(-.25,.75),ylim=(1.86,-1.51),yticks=[-1,0,1,1.5])
        ax.set_xticks([0,.25,.5],["First eclipse","Between","Second eclipse"])
        ax.grid(axis="y",color=PALE,lw=.8)
        if not j:
            ax.set_ylabel("Light lost / mean dip depth")


def main_panel(d,x):
    b=json.loads((HERE/"gaia_budget.json").read_text())
    slow=json.loads((HERE/"gaia_slow.json").read_text())
    f=plt.figure(figsize=(13.5,10.1))
    f.text(.064,.95,"INCONCLUSIVE    /    GAIA DR4    /    PAIRED COLOURS",color=TEAL,weight="bold",fontsize=12)
    f.text(.064,.895,"Does the gap between the dips shrink in red light?",weight="bold",fontsize=23)
    f.text(.064,.853,"Each scan measured blue and red about eight seconds apart. Lower points mean a deeper dip.",color=MUTE,fontsize=13)
    legend(f,.843)
    examples(f,d,x)
    f.text(.064,.434,"The three groups could still overlap",fontsize=17,weight="bold")
    f.text(.064,.401,"The test used the same eclipse order in both colours. All three working ranges cross zero.",color=MUTE,fontsize=12)
    ax=f.add_axes([.229,.157,.61,.197])
    lab=[]
    ax.axvline(0,c=INK,lw=1,ls="--")
    for y,g,c,label in zip([2,1,0],ORDER,COLORS,["Unequal","Intermediate","Similar"]):
        a=b[g]
        m=a["median"]
        lo=min(a["low"],slow[g]["low"])
        hi=max(a["high"],slow[g]["high"])
        ax.errorbar(m,y,xerr=[[m-lo],[hi-m]],fmt="D",capsize=4,color=c,ms=8,lw=2.3,zorder=3)
        ax.text(.096,y,f"{m:+.3f}",va="center",color=c,weight="bold",fontsize=12)
        lab.append(label+"   ·   "+str(sum(x.group==g)))
    ax.set(xlim=(-.067,.12),ylim=(-.55,2.55))
    ax.set_yticks([2,1,0],lab)
    ax.set_xticks([-.05,0,.05,.10],["−0.05","No change","+0.05","+0.10"])
    ax.set_xlabel("Paired change in relative eclipse depth, A(blue) − A(red)",labelpad=8)
    ax.grid(axis="x",color=PALE)
    ax.tick_params(axis="both",length=0,pad=7)
    f.text(.064,.052,"Top panels show individual scans and four-harmonic fits. After scaling, unchanged relative dips would coincide at both minima.",fontsize=10,color=MUTE)
    f.text(.064,.028,"Diamonds show medians. Bars include scan groups, half-year blocks, system sampling, control scatter, method choices and calibration.",fontsize=10,color=MUTE)
    write(f,"gaia")


def forest(x):
    q=x[x.group=="unequal"].sort_values(["included","KIC"],ascending=[False,True])
    f=plt.figure(figsize=(11.6,11.7))
    f.text(.065,.951,"INCONCLUSIVE    /    ALL 20 UNEQUAL PAIRS",weight="bold",color=TEAL,fontsize=12)
    f.text(.065,.906,"What the earlier colours predicted",fontsize=23,weight="bold")
    f.text(.065,.868,"The model predicts more change than Gaia measures in 11 of the 13 overlaps.",fontsize=12.2,color=MUTE)
    f.legend(handles=[Line2D([],[],color=TEAL,marker="o",lw=1.4,label="Gaia and working range"),
                      Line2D([],[],color=RED,marker="D",lw=1.2,label="Forecast and model spread")],
                      loc="upper left",frameon=False,ncol=2,bbox_to_anchor=(.056,.85))
    ax=f.add_axes([.176,.144,.76,.648])
    ax.axvline(0,c=INK,lw=1,ls="--")
    ax.axhspan(5.55,6.45,color=PALE,alpha=.55)
    ax.text(-.466,6,"No earlier red–infrared fit for the six pairs below",va="center",color=MUTE,fontsize=10.2)
    ticks=[]
    for i,(k,a) in enumerate(q.iterrows()):
        y=19-i-(i>=13)
        ticks.append(y)
        ax.errorbar(a.contrast,y+.095,xerr=[[a.contrast-a.lower],[a.upper-a.contrast]],
                    fmt="o",color=TEAL,lw=1.4,ms=6.2,capsize=3)
        if a.included:
            ax.errorbar(a.pred,y-.155,xerr=[[a.pred-a.model_min],[a.model_max-a.pred]],fmt="D",
                        color=RED,lw=2.2,ms=5,capsize=2.5)
    ax.set_yticks(ticks,[str(k) for k in q.index])
    ax.set(ylim=(-.6,19.75),xlim=(-.475,.315))
    ax.set_xlabel("Paired change in eclipse inequality, A(blue) − A(red)",labelpad=9)
    ax.grid(axis="x",color=PALE)
    ax.set_title("Kepler ID",loc="left",fontsize=10,color=MUTE)
    f.text(.064,.067,"KIC 10861842 failed the depth cut. Its red scans include a fourfold spike. The scan panel shows why it is missing.",fontsize=10,color=MUTE)
    f.text(.064,.041,"Orange spans only the atmosphere choices. Input measurement errors are additional. Every green range includes zero.",fontsize=10,color=MUTE)
    write(f,"gaia_pairs")


def contamination(d,x):
    f=plt.figure(figsize=(13.4,5.9))
    f.text(.06,.92,"INCONCLUSIVE    /    SCANS THAT LIMIT THE TEST",color=TEAL,fontsize=11.5,weight="bold")
    f.text(.06,.834,"A few very bright readings can overwhelm a dip",fontsize=22,weight="bold")
    f.text(.06,.764,"The same scans in the broad G band stay much closer to the star’s usual brightness.",fontsize=12.5,color=MUTE)
    for j,(k,tag) in enumerate([(10861842,"Failed depth cut"),(7878402,"Passed, unstable"),(11341950,"Passed, unstable")]):
        a=x.loc[k]
        v=d[d.source_id==str(x.at[k,"dr4"])]
        ax=f.add_axes([.083+.31*j,.201,.27,.434])
        for b,col,m in (("g",MUTE,"x"),("bp",BLUE,"o"),("rp",RED,"^")):
            p=((v[b+"_tdb"].to_numpy()-a.anchor)*a.frequency+.25)%1-.25
            y=v[b+"_flux"]/v[b+"_flux"].median()
            ax.scatter(p,y,s=21,marker=m,alpha=.74,color=col,lw=.75,label=b.upper())
        ax.set_title(f"{k}  ·  {tag}",loc="left",fontsize=11.4)
        ax.set(xlim=(-.25,.75),ylim=(0,9.8),yticks=[1,3,5,7,9])
        ax.set_xticks([0,.25,.5],["First dip","Between","Second dip"])
        ax.grid(axis="y",color=PALE)
        if j==0:
            ax.set_ylabel("Flux / median flux")
            ax.legend(loc="upper right",frameon=False,fontsize=9.5)
    f.text(.06,.058,"All retained scans are shown. A peak in one colour alone calls for a check of nearby light and processing flags.",color=MUTE,fontsize=11)
    write(f,"gaia_limits")


def main():
    d=prepare(data())
    d=d[d.use]
    x=read("gaia_colours").set_index("KIC")
    q=read("gaia_results").set_index("KIC")
    main_panel(d,q)
    forest(q)
    contamination(d,x)


if __name__=="__main__":
    main()
