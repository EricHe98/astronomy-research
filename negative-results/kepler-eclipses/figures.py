"""Evidence plots, common scales and a labelled geometry diagram. Matplotlib only."""
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle,FancyArrowPatch
from basics import read,C,HERE,save,basis,QUAD
from paired import series
from fitting import fit
from optical import arrays

INK="#142C42"
MUTE="#486279"
BLUE="#175DB2"
RED="#BD480C"
TEAL="#007969"
PALE="#D9E4ED"
COLORS=[TEAL,"#526F9B","#637581"]
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"text.color":INK,"axes.labelcolor":INK,
                    "xtick.color":MUTE,"ytick.color":MUTE,"axes.spines.top":False,"axes.spines.right":False,
                    "axes.edgecolor":PALE,"axes.titleweight":"bold","axes.titlecolor":INK,"axes.titlepad":10,
                    "figure.facecolor":"white","savefig.facecolor":"white","axes.axisbelow":True})


def write(fig,name):
    fig.savefig(HERE/(name+".png"),dpi=160,metadata={"Software":"Matplotlib"})
    plt.close(fig)


def binned(k,b):
    z=series(k,b)
    vals,c,avg,res=fit(*arrays(z)[:4])
    peak=np.mean(basis(QUAD[2:])@c)+avg
    scale=peak*(vals["d1"]+vals["d2"])/2
    z["loss"]=(peak-(basis(z.px)@c+avg+res))/scale
    z["u"]=(z.px+.25)%1-.25
    z["cell"]=np.floor((z.u+.25)*40)
    rows=[]
    for cell,g in z.groupby("cell"):
        y=g.groupby("season").loss.mean()
        if len(y)<2:
            continue
        # Bin positions and means are equally weighted by season. Show dispersion and a noise floor.
        yy=y.mean()
        ee=max(y.std(ddof=1)/np.sqrt(len(y)),g.err.median()/scale/np.sqrt(len(g)),.005)
        rows.append(dict(KIC=k,band=b,phase=g.groupby("season").u.mean().mean(),loss=yy,
                         error=ee,epochs=len(y),frames=len(g)))
    t=np.linspace(-.235,.735,450)
    return pd.DataFrame(rows),t,(peak-(basis(t)@c+avg))/scale


def main():
    a=read("pairs").query("included")
    budget=json.loads((HERE/"budget.json").read_text())
    f=plt.figure(figsize=(13.5,10.1))
    f.text(.065,.954,"PROBABLE    /    KEPLER CLOSE PAIRS",color=TEAL,fontsize=12,weight="bold")
    f.text(.065,.903,"The two dips grow more alike in infrared light",fontsize=25,weight="bold")
    f.text(.065,.865,"The stars take turns covering each other. A deeper dip means more light disappeared.",fontsize=13,color=MUTE)
    handles=[Line2D([],[],ls=style,marker="o",ms=5,lw=2.1,color=col,label=label)
             for col,label,style in [(BLUE,"Visible light  ·  ZTF r  /  unchanged shape","--"),(RED,"Infrared  ·  NEOWISE W1","-")]]
    f.legend(handles=handles,loc="upper left",bbox_to_anchor=(.057,.849),frameon=False,ncol=2,handlelength=3)
    records=[]
    for j,(k,title) in enumerate([(5022908,"Near the group median"),(4947528,"Smallest change, uncertain alone")]):
        ax=f.add_axes([.087+.478*j,.494,.394,.246])
        for b,col,style in [("r",BLUE,"--"),("w1",RED,"-")]:
            z,x,y=binned(k,b)
            records.append(z)
            ax.plot(x,y,ls=style,color=col,lw=1.8)
            ax.errorbar(z.phase,z.loss,yerr=z.error,fmt="o",ms=3.6,color=col,markeredgecolor="white",
                       markeredgewidth=.45,elinewidth=1.,capsize=1.7)
        ax.set_title(title+"  ·  "+str(k),loc="left",fontsize=12)
        ax.grid(axis="y",color=PALE,lw=.7)
        ax.set(xlim=(-.25,.75),ylim=(1.45,-.18),yticks=[0,.5,1,1.4])
        ax.set_xticks([0,.25,.5],["First eclipse","Between","Second eclipse"])
        if not j:
            ax.set_ylabel("Light lost / mean dip depth")
    save(pd.concat(records),"figure_points")
    f.text(.066,.427,"How much did the difference shrink?",fontsize=17,weight="bold")
    f.text(.066,.393,"A dot represents one pair. Diamonds show group medians with 95% resampling intervals.",color=MUTE,fontsize=11.5)
    ax=f.add_axes([.222,.153,.706,.197])
    ax.axvline(0,color=INK,ls="--",lw=1.1)
    ax.set_xlim(-.092,.215)
    ax.set_ylim(-.44,2.54)
    for y,group,col in zip((2,1,0),("unequal","intermediate","similar"),COLORS):
        v=a[a.group==group].change.sort_values().to_numpy()
        off=np.random.default_rng(913+y).uniform(-.098,.098,len(v))
        ax.scatter(v,y+.14+off,s=30,color=col,edgecolor="white",lw=.7,zorder=3)
        u=budget["resampled"][group]
        pre=np.median(v)
        ax.errorbar(pre,y-.16,xerr=[[pre-u["low"]],[u["high"]-pre]],fmt="D",ms=7.5,elinewidth=2.3,
                    color=col,markeredgecolor="white",capsize=3,zorder=5)
        ax.text(.21,y-.17,f"{pre:+.3f}",ha="right",va="center",color=col,weight="bold")
    ax.set_yticks([2,1,0],["Most unequal  ·  14","Intermediate  ·  23","Most alike  ·  21"])
    ax.set_xticks([-.05,0,.05,.1,.15,.2],["−0.05","No change","+0.05","+0.10","+0.15","+0.20"])
    ax.set_xlabel("Decrease in eclipse inequality from visible to infrared light",labelpad=8)
    ax.grid(axis="x",color=PALE,lw=.65)
    for side in ["left","bottom"]:
        ax.spines[side].set_visible(False)
    ax.tick_params(axis="both",length=0,pad=7)
    f.text(.066,.053,"Groups were selected from Kepler before the colour test. Usable pairs numbered 58 of 91. The six missing unequal pairs remain unknown.",fontsize=10,color=MUTE)
    f.text(.066,.029,"Top points average seasons in 1/40-orbit bins. Bars show seasonal or measurement error, whichever is larger. Curves are fits to individual exposures.",fontsize=9.8,color=MUTE)
    write(f,"eclipses")


def diagram():
    f=plt.figure(figsize=(12.4,4.1))
    f.text(.045,.88,"Why compare two eclipses?",fontsize=20,weight="bold")
    f.text(.955,.886,"ILLUSTRATION   /   NOT TO SCALE",ha="right",fontsize=10,weight="bold",color=MUTE)
    ink="#A23E1D"
    for j in range(3):
        ax=f.add_axes([.042+.306*j,.28,.285,.46])
        ax.set(xlim=(-2.1,2.1),ylim=(-1.1,1.1),aspect="equal")
        ax.axis("off")
        h,c=[(-1,.99),(-.38,.30),(.30,-.38)][j]
        hot=Circle((h,.05),.90,facecolor="#FFD66E",edgecolor="#AC661D",linewidth=1.7)
        cool=Circle((c,-.06),.74,facecolor="#B84E29",edgecolor="#7A2C16",linewidth=1.7)
        for s in ((cool,hot) if j==2 else (hot,cool)):
            ax.add_patch(s)
        if j==0:
            ax.text(h,0,"Hotter",ha="center",va="center",weight="bold",color=INK)
            ax.text(c,-.08,"Cooler",ha="center",va="center",weight="bold",color="white")
        else:
            ax.text(c if j==1 else h,-.06 if j==1 else .05,"In front",ha="center",va="center",
                    color="white" if j==1 else INK,weight="bold")
        x=.184+.306*j
        f.text(x,.221,["Side by side","Cooler star in front","Hotter star in front"][j],weight="bold",ha="center",fontsize=13)
        f.text(x,.156,["Both faces contribute.","A bright patch is hidden.","A dimmer patch is hidden."][j],ha="center",fontsize=11,color=MUTE)
    f.text(.5,.046,"The same overlap hides more visible light on the hotter face. In infrared light, the two faces can look more alike.",ha="center",fontsize=11.5)
    write(f,"geometry")


def cases():
    u=read("uncertainties")
    f,axes=plt.subplots(1,3,figsize=(14.5,9))
    f.subplots_adjust(left=.083,right=.979,bottom=.12,top=.83,wspace=.44)
    f.text(.046,.936,"Probable group trend, uneven evidence for individual pairs",fontsize=21,weight="bold")
    f.text(.046,.893,"The dotted line marks no change between bands. Each row shows one Kepler pair and its working uncertainty range.",fontsize=11.5,color=MUTE)
    for ax,g,title,col in zip(axes,["unequal","intermediate","similar"],["Most unequal","Intermediate","Most alike"],COLORS):
        z=u[u.group==g].sort_values("change",ascending=False).reset_index(drop=True)
        ax.axvline(0,color=INK,lw=1.1,ls=":")
        ax.set(xlim=(-.37,.52),ylim=(22.8,-.9))
        for j,r in z.iterrows():
            ax.hlines(j,r.expanded_low,r.expanded_high,color=col,lw=1.35)
            ax.scatter(r.change,j,s=29,c=col,edgecolor="white",lw=.5,zorder=4)
        ax.set_yticks(range(len(z)),z.KIC.astype(str),fontsize=9.5)
        ax.set_title(title+"   /   "+str(len(z)),fontsize=13,loc="left")
        ax.grid(axis="x",color=PALE)
        ax.set_xlabel("Visible minus infrared inequality")
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y",length=0)
    f.text(.046,.035,"Whiskers combine full-year and infrared-season scatter, a control floor and sensitivity to the method. Individual ranges are not simultaneous confidence limits.",fontsize=10.5,color=MUTE)
    write(f,"individual")


if __name__=="__main__":
    main()
    diagram()
    cases()
