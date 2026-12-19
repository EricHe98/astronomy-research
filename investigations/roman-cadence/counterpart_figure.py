"""The independent clocks, the timing scatter and every coincident blank Roman row."""
from primary_figure import INK,GOOD,EARLY,OLD,MUTED,plt
from counterpart_images import FOUR
from windows import HERE,read,np


def axis_style(ax):
    ax.set_axisbelow(True)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6)


def figure():
    t=read("counterpart_pairs")
    trial=read("counterpart_trials")
    blanks=t[t.blank]
    a=blanks[blanks.frac<=.01].set_index("id").loc[FOUR]
    b=read("counterpart_phases").set_index("id").loc[FOUR]
    assert len(blanks)==20 and len(a)==len(b)==4
    plt.rcParams.update({"text.color":INK,"font.size":10,"xtick.color":MUTED,"ytick.color":INK,"axes.labelcolor":INK})
    fig=plt.figure(figsize=(11.8,8.7),facecolor="white")
    fig.text(.045,.945,"Four Roman entries have a close match to an older pulse",weight="bold",size=18)
    fig.text(.045,.905,"We compared 276 known variables with all 17,468 periodic entries in the Cao catalogue. Twenty nearby entries had no listed counterpart.",size=10.25)
    fig.text(.045,.847,"OGLE",weight="bold",size=11)
    fig.text(.122,.847,"Roman ID",weight="bold",size=11)
    fig.text(.305,.847,"Period difference",weight="bold",size=12)
    fig.text(.685,.847,"Timing after 13 years",weight="bold",size=12)
    ax=fig.add_axes([.305,.605,.288,.212])
    phase=fig.add_axes([.685,.605,.265,.212])
    for x in [ax,phase]:
        axis_style(x)
        x.set(ylim=(3.5,-.5),yticks=[])
        x.axvline(0,lw=1,color=MUTED)
        x.grid(axis="x",c="#e2e9ec",lw=.9)
    for j,name in enumerate(FOUR):
        s=a.loc[name]
        p=b.loc[name]
        y=.605+.212*(3.5-j)/4
        fig.text(.045,y,name[-5:],va="center",family="monospace",size=11)
        fig.text(.122,y,s.source,va="center",family="monospace",size=10.5)
        ax.errorbar((s.roman_h-s.ogle_h)*3600,j,xerr=np.hypot(s.roman_err_h,s.ogle_err_h)*3600,
                    color=GOOD,fmt="o",capsize=4,mew=1.5,lw=1.6)
        phase.errorbar(p.residual,j-.11,xerr=p.adopted,color=EARLY,fmt="o",capsize=4,mew=1.5,lw=1.6)
        phase.plot(p.alternative,j+.14,"D",ms=6.5,mfc="white",mec=OLD,mew=1.2)
    ax.set(xlim=(-9,9),xticks=np.arange(-8,9,4),xlabel="Roman minus OGLE  ·  seconds")
    phase.set(xlim=(-.36,.36),xticks=[-.25,0,.25],xlabel="Offset from expected phase  ·  cycles")
    for x in [-.25,.25]:
        phase.axvline(x,c=MUTED,ls="--",lw=1.)
    fig.text(.045,.504,"Period bars use catalogue uncertainties. Timing bars include the scatter of 105 named matches. Diamonds allow for repeated pointing offsets.",color=MUTED,size=9.4)
    fig.text(.045,.445,"How close were the other entries?",weight="bold",size=12)
    fig.text(.558,.445,"How often did chance give four matches?",weight="bold",size=12)
    a1=fig.add_axes([.102,.17,.36,.235])
    a2=fig.add_axes([.60,.17,.343,.235])
    for x in [a1,a2]:
        axis_style(x)
        x.grid(axis="y",c="#dce5ea",lw=.8)
    a1.set(xlim=(-.04,2.04),yscale="log",xticks=[0,.5,1,1.5,2],xlabel="Separation from OGLE (arcsec)",ylabel="Period difference (%)")
    a1.scatter(blanks.sep,blanks.frac*100,color=MUTED,s=27)
    a1.scatter(a.sep,a.frac*100,color=GOOD,s=52,ec="white",lw=.6,zorder=4)
    a1.axhline(1,color=OLD,ls="--",lw=1.3)
    a1.text(.04,1.32,"1% window",size=9,color=OLD)
    a1.set_ylim(.006,max(230,blanks.frac.max()*175))
    a1.set_yticks([.01,.1,1,10,100],labels=["0.01","0.1","1","10","100"])
    a1.text(1.05,.022,"Four proposals",color=GOOD,size=10,weight="bold")
    for name,shift,c,label in [("displaced",-.18,EARLY,"Shift positions"),("rotated",.18,MUTED,"Swap periods")]:
        v=trial.loc[trial.trial.eq(name),"blank_two_1pct"]
        counts=np.bincount(v,minlength=5)
        x=np.arange(5)+shift
        a2.bar(x,counts,width=.33,color=c,label=label)
        for xx,n in zip(x,counts):
            if n:
                a2.text(xx,n+6,str(n),color=c,size=9,ha="center")
    a2.axvline(4,color=GOOD,lw=1.6)
    a2.text(3.87,33,"Real sky",rotation=90,color=GOOD,weight="bold",ha="right")
    a2.set(xlim=(-.55,4.4),ylim=(0,248),xticks=range(5),yticks=[0,50,100,150,200],
           xlabel="Pairs within 2″ and 1% in period",ylabel="Number of trials")
    a2.legend(loc="upper center",bbox_to_anchor=(.62,1.03),frameon=False,fontsize=9)
    fig.text(.045,.073,"None of 256 sky shifts or 275 period swaps produced four blank matches. Both checks reuse stars and cannot give independent odds.",size=9.7)
    fig.text(.045,.041,"A close period is only the first test. Images must show which star changes brightness, and a close blend can remain unresolved.",size=9.7,color=MUTED)
    fig.savefig(HERE/"catalogue-clocks.png",dpi=155)
    plt.close(fig)


if __name__=="__main__":
    figure()
