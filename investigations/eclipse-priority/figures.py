"""Evidence plates and illustrative orbital diagram. All photometric points are real."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle,Ellipse
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd
from epochs import read
from census import HERE,save,CACHE
from optical_scores import series
from ground_phase import ANCHOR
from scores import START

INK="#162D46"
MUTED="#50637B"
LINE="#D4E0E8"
AMBER="#BB4B18"
TEAL="#00756B"
BLUE="#2454AD"
PURPLE="#86528A"
SAND="#FFF3E8"
ICE="#E9F4F3"

plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.spines.top":False,
    "axes.spines.right":False,"axes.spines.left":False,"axes.spines.bottom":False,
    "axes.labelcolor":INK,"axes.titlecolor":INK,"xtick.color":MUTED,"ytick.color":MUTED,
    "text.color":INK,"xtick.major.size":0,"ytick.major.size":0,"pdf.fonttype":42})

BINS=[]


def headline(f,kicker,title,subtitle):
    f.text(.065,.953,kicker,fontsize=10,weight="bold",color=TEAL,va="top")
    f.text(.065,.902,title,fontsize=20,weight="bold",va="top")
    f.text(.065,.842,subtitle,fontsize=11.3,color=MUTED,va="top")


def finish(f,name):
    f.savefig(HERE/(name+".png"),dpi=145,facecolor="white",metadata={"Software":"Matplotlib"})
    plt.close(f)


def folded(ax,r,field,color,limits,show_y,title=True,band="I",tag="iii",nb=32):
    """A periodic display only. No model curves or target-dependent clipping."""
    star=r.iii if tag=="iii" else r.ogle
    t,y,e=series(tag,band,star)
    keep=np.isfinite(t+y+e)&(e>0)
    t,y,e=t[keep],y[keep],e[keep]
    y=y-np.median(y)
    period=getattr(r,field)
    phase=((t-r.hjd)/period+.25)%1
    year=np.floor((t-ANCHOR)/365.25).astype(int)
    assert y.min()>=limits[1] and y.max()<=limits[0],(r.ogle,y.min(),y.max())
    ax.set_ylim(*limits)
    ax.set_xlim(0,1)
    ax.set_facecolor("#F4F7FA")
    ax.grid(axis="y",color="white",lw=1.1)
    ax.set_axisbelow(True)
    ax.scatter(phase,y,s=6,color=INK,alpha=.34,edgecolors="none",rasterized=True)
    for j in range(nb):
        ii=np.flatnonzero(np.floor(nb*phase).astype(int)==j)
        years=np.unique(year[ii])
        if len(ii)<5 or len(years)<3:
            continue
        med=np.median(y[ii])
        omit=np.array([np.median(y[ii[year[ii]!=b]]) for b in years])
        err=np.sqrt((len(years)-1)*np.var(omit))
        unc=max(err,np.median(e[ii])/np.sqrt(len(ii)))
        p=(j+.5)/nb
        ax.errorbar(p,med,yerr=unc,fmt="o",ms=4.2,capsize=1.5,color=color,mec="white",mew=.65,
                    ecolor=color,elinewidth=1.3,zorder=4)
        BINS.append(dict(ogle=r.ogle,release=tag,field=field,band=band,bins=nb,bin_index=j,
                         observations=len(ii),years=len(years),phase=p,dm=med,error=unc))
    ax.set_xticks([0,.25,.5,.75,1],["0","¼","½","¾","1"])
    ax.tick_params(labelsize=9)
    if not show_y:
        ax.tick_params(labelleft=False)
    else:
        ax.set_ylabel("Dimming (mag)",fontsize=9)
    label={"p3":"Gaia DR3","period4":"Gaia DR4","current":"OGLE"}[field]
    ax.set_title((label+"   ·   " if title else "")+f"{period*24:.3f} h",color=color,
                 weight="bold",fontsize=11,pad=8)


def main_plate():
    d=read("catalogue_counts")
    e=read("catalogue_errors")
    f=plt.figure(figsize=(12,8.2))
    headline(f,"ECLIPSE TIMING    /    PROBABLE WARNING",
        "When Gaia changes the period, check both clocks",
        "In 701 systems the releases disagreed. Ground observations disputed 697 old periods and 168 replacements.")
    ax=f.add_axes([.309,.534,.579,.22])
    ax.set_xlim(0,1.02)
    ax.set_ylim(-.55,2.6)
    ax.set_xticks([0,.25,.5,.75,1])
    ax.xaxis.set_major_formatter(PercentFormatter(1))
    ax.grid(axis="x",color=LINE)
    ax.set_yticks([])
    for i,(k,label) in enumerate([("stable","Main sample"),("all_pre_gaia","Pre-Gaia catalogue"),("added_outside","Additional systems")]):
        row=d[(d["sample"]==k)&(d.area=="both")&(d.tier==0)&(d.rule=="standard")].iloc[0]
        expect=e[(e["sample"]==k)&(e.area=="both")&(e.tier==0)]
        y=2-i
        ax.text(-.425,y,label,fontsize=10.5,va="center",weight="bold")
        ax.plot([1-row.new_compatible/row.n,row.disputed/row.n],[y,y],color=LINE,lw=3,zorder=1)
        for metric,number,c,marker,side in [("dispute",row.disputed,AMBER,"o",1),("match4",row.n-row.new_compatible,BLUE,"D",-1)]:
            q=expect[expect.metric==metric]
            lo,hi=q.low.min(),q.high.max()
            if metric=="match4":
                lo,hi=1-hi,1-lo
            centre=number/row.n
            ax.errorbar(centre,y,xerr=[[centre-lo],[hi-centre]],color=c,marker=marker,ms=7,
                        elinewidth=2,capsize=4,mec="white",mew=1,zorder=3)
            ax.text(1.044 if side>0 else .029,y,f"{number:.0f}/{row.n}",va="center",color=c,
                    fontsize=10.5,weight="bold")
    ax.text(.007,2.54,"◆  DR4 disputed",weight="bold",color=BLUE,fontsize=10,va="bottom")
    ax.text(1.015,2.54,"DR3 disputed  ●",weight="bold",color=AMBER,ha="right",fontsize=10,va="bottom")
    f.text(.065,.444,"The same 463 observations, folded on three different periods",fontsize=14.5,weight="bold")
    f.text(.065,.409,"OGLE-LMC-ECL-04155    /    Only the ground period lines up the two eclipses in these older observations.",
           color=MUTED,fontsize=10.4)
    a=read("verdicts")
    r=next(a[a.ogle.eq("OGLE-LMC-ECL-04155")].itertuples())
    for j,(field,c) in enumerate(zip(["p3","period4","current"],[AMBER,BLUE,TEAL])):
        ax=f.add_axes([.078+j*.304,.158,.278,.18])
        folded(ax,r,field,c,(.56,-.13),j==0,nb=36)
    f.text(.5,.096,"Fraction of one proposed cycle   ·   fainter points fall lower",ha="center",fontsize=10)
    f.text(.065,.046,"Top   Share disputed within each flagged set. Bars span 95% sky resampling limits. Sets overlap. Half and double count as compatible.",
           color=MUTED,fontsize=9)
    f.text(.065,.022,"Bottom   OGLE-III I band. Grey dots are individual visits. Coloured medians have observing-year error bars. Gaia DR3 and DR4, OGLE.",
           color=MUTED,fontsize=9)
    finish(f,"warning")


def cases():
    a=read("verdicts")
    selections=[
        ("OGLE-LMC-ECL-12109","DR4 recovers the longer clock"),
        ("OGLE-SMC-ECL-01594","The later-visit screen wrongly calls for a recheck"),
        ("OGLE-SMC-ECL-03299","One half-year carries the later-visit fit"),
        ("OGLE-LMC-ECL-02140","The only early I-band vote for DR3 in 501 tests"),
        ("OGLE-LMC-ECL-09282","DR3 gives half the ground period and DR4 gives 1½ times it"),
    ]
    f=plt.figure(figsize=(12,13))
    f.text(.065,.973,"OBSERVING BEFORE GAIA    /    OGLE-III  •  I BAND",color=TEAL,weight="bold",fontsize=10)
    f.text(.065,.937,"Five ways the period check can go",fontsize=20,weight="bold")
    f.text(.065,.909,"Each row repeats exactly the same measurements. Lower means fainter. Timing can slip even at a compatible period.",
           color=MUTED,fontsize=10.5)
    for j,(label,note) in enumerate(selections):
        r=next(a[a.ogle.eq(label)].itertuples())
        y=.751-j*.167
        f.text(.07,y+.122,label,fontsize=11.5,weight="bold")
        f.text(.333,y+.122,note,fontsize=10.5,color=MUTED)
        for l,(key,c) in enumerate(zip(["p3","period4","current"],[AMBER,BLUE,TEAL])):
            ax=f.add_axes([.079+l*.305,y,.276,.085])
            folded(ax,r,key,c,(.93,-.56),l==0,nb=24)
    f.text(.5,.044,"Fraction of one proposed cycle",ha="center",fontsize=10.5)
    f.text(.066,.016,"Grey dots show all visits. Medians require five visits in three observing years. Bars use year deletions with a formal noise floor.",
           fontsize=9.1,color=MUTED)
    finish(f,"counterexamples")


def choices():
    f=plt.figure(figsize=(12,7.5))
    headline(f,"FOLLOW-UP COST    /    INCONCLUSIVE RANKING TEST",
             "How many disputed periods would a recheck catch?",
             "The same 1,200 and 562 measurable stars enter each strategy. At 25% of the list, the budgets are 300 and 140 checks.")
    v=read("intervals")
    methods=[("rank","Old Gaia rank",INK,"s"),("stability","Reprocessing change",PURPLE,"^"),
             ("later","Later observations",TEAL,"o"),("catalogue","New catalogue",BLUE,"D")]
    for j,(area,title) in enumerate([("lmc","Large Cloud direction   ·   506 disputes"),
                                     ("smc","Small Cloud direction   ·   119 disputes")]):
        ax=f.add_axes([.087+j*.47,.255,.391,.442])
        s=v[(v.area==area)&(v["mode"]=="crossed")]
        ax.grid(color=LINE,axis="y",lw=.8)
        ax.plot([0,80],[0,80],ls="--",color=MUTED,lw=1.2,zorder=1,label="Random expectation")
        for i,(k,label,col,marker) in enumerate(methods):
            q=s[s.metric.eq("recall_"+k)].groupby("cost").agg({"point":"first","low":"min","high":"max"})
            pt=q.point.to_numpy()*100
            ax.errorbar(q.index.to_numpy()+1.37*(i-1.5),pt,
                        yerr=np.maximum(0,np.array([pt-q.low.to_numpy()*100,q.high.to_numpy()*100-pt])),
                        color=col,marker=marker,linestyle="none",ms=6,capsize=3,elinewidth=1.5,
                        label=label,zorder=4+i)
        ax.set_xlim(4,81)
        ax.set_ylim(-1.5,104)
        ax.set_yticks([0,25,50,75,100])
        ax.set_xticks([10,25,50,75])
        ax.yaxis.set_major_formatter(PercentFormatter(100))
        ax.xaxis.set_major_formatter(PercentFormatter(100))
        ax.set_xlabel("Share of list rechecked",labelpad=9)
        ax.set_title(title,weight="bold",fontsize=11.5,pad=15)
        if not j:
            ax.set_ylabel("Share of all disputes caught",labelpad=6)
            handles,labels=ax.get_legend_handles_labels()
    f.legend(handles,labels,loc="lower center",bbox_to_anchor=(.5,.095),ncol=5,frameon=False,
             fontsize=9.6,columnspacing=1.25,handlelength=1.9,handletextpad=.55)
    f.text(.064,.053,"Bars span crossed 95% limits over fields and time blocks. Points are offset horizontally for legibility. Costs use whole stars.",
           color=MUTED,fontsize=9.5)
    f.text(.064,.024,"Three half-year draws gave no measurable list and tripped the code’s veto. The simple catalogue check remains competitive.",
           fontsize=9.5,color=MUTED)
    finish(f,"cost")


def diagram():
    f=plt.figure(figsize=(12,4.9))
    f.text(.061,.922,"READING A BINARY LIGHT CURVE    /    SCHEMATIC",weight="bold",color=TEAL,fontsize=10)
    f.text(.061,.824,"Two dips can belong to one orbit",weight="bold",fontsize=19)
    f.text(.061,.746,"Viewed nearly edge-on, each star takes a turn passing in front. Similar dips can make the apparent cycle half as long.",
           color=MUTED,fontsize=10.6)
    ax=f.add_axes([.045,.20,.91,.467])
    ax.set_aspect("equal")
    ax.set_xlim(-1.28,11.28)
    ax.set_ylim(-1.40,1.38)
    ax.axis("off")
    for i,caption in enumerate(["First eclipse","Apart on the sky","Second eclipse","Apart again","One orbit later"]):
        x=i*2.5
        ax.add_patch(Ellipse((x,.32),1.81,.38,fc="none",ec="#A7BDCE",lw=1.25,ls="--"))
        angle=i*np.pi/2
        dx=.86*np.sin(angle)
        dy=.16*np.cos(angle)
        stars=[(x-dx,.32+dy,.413,"#F2A747"),(x+dx,.32-dy,.36,"#4695B9")]
        if dy<0:
            stars=stars[::-1]
        for u,v,r,c in stars:
            ax.add_patch(Circle((u,v),r,fc=c,ec=INK,lw=1.35))
        ax.text(x,-.59,caption,ha="center",fontsize=10.7,weight="bold")
        ax.text(x,-.97,["Start","¼ orbit","½ orbit","¾ orbit","Full orbit"][i],
                ha="center",fontsize=10.2,color=MUTED)
    f.text(.061,.122,"On a simple circular orbit, the two eclipses can be separated by exactly half a period. An eccentric orbit can change that spacing.",
           fontsize=10)
    f.text(.061,.060,"The check allows half or double a published period. It cannot tell which star is in front. Sizes and paths are illustrative.",
           fontsize=9.7,color=MUTED)
    finish(f,"orbit")


if __name__=="__main__":
    main_plate()
    cases()
    choices()
    diagram()
    save(pd.DataFrame(BINS),"plot_bins")
