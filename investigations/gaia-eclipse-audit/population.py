"""Population figure. One point per measurable object and a common spatial/time envelope."""
from matplotlib.ticker import PercentFormatter
from illustrations import plt,Line2D,finish,NAVY,GREY,GRID,BLUE,AMBER,GREEN
from catalogues import read,np,pd


def interval(table,group):
    a=table[table.group==group]
    assert set(a.days)=={45,90,180}
    return a.ratio_lo.min(),a.ratio_hi.max()


def stack(ratios):
    # Individual points with small, repeatable vertical jitter, independent of order in input.
    return np.random.default_rng(1018+len(ratios)).uniform(-.265,.265,len(ratios))


def main():
    inside=read("processing")
    outside=read("outer_result").query("independent and well_sampled")
    first=read("processing_intervals")
    second=read("outer_intervals").query("set=='outside'")
    f=plt.figure(figsize=(11.7,6.9))
    ax=f.add_axes([.244,.243,.557,.56])
    f.text(.048,.932,"How much of the predicted eclipse pattern survived?",fontsize=19,fontweight="bold")
    f.text(.048,.874,"The same Gaia visits, processed twice. Every dot is one star. At 100%, the fitted strength of the pattern stayed the same.",
           color=GREY,fontsize=10.2)
    ax.set(xlim=(-.47,1.47),ylim=(-.65,4.15),yticks=[],xticks=[-.4,0,.25,.5,.75,1.,1.4])
    ax.xaxis.set_major_formatter(PercentFormatter(1.,decimals=0))
    ax.tick_params(axis="x",length=0,pad=9)
    ax.spines[["left","bottom"]].set_visible(False)
    ax.grid(axis="x",color=GRID,lw=.7)
    ax.axvline(1,lw=1.25,color=NAVY,ls=(0,(4,3)))
    ax.axvline(0,lw=.8,color=GREY)
    ax.axhline(1.75,lw=.7,color=GRID)
    ax.set_xlabel("Strength of the original pattern in DR4 relative to DR3",labelpad=11)
    f.text(.048,.82,"STARS COMPARED",fontsize=9,fontweight="bold",color=GREY)
    f.text(.831,.82,"MEDIAN AND RANGE",fontsize=9,fontweight="bold",color=GREY)
    for j,(g,r,context,original) in enumerate([(inside,first,"Roman field",[191,72]),
                                               (outside,second,"Outside both visits",[241,83])]):
        for i,(kind,c,name) in enumerate([("unmatched",AMBER,"Candidates"),("known",BLUE,"Known binaries")]):
            s=g[g[kind]].sort_values("source_id")
            y=3.5-j*2.5-i
            a=s.ratio.to_numpy()
            assert np.isfinite(a).all() and a.min()>-.45 and a.max()<1.45
            lo,hi=interval(r,kind)
            med=np.median(a)
            ax.scatter(a,y+stack(a),s=14,c=c,alpha=.50,linewidths=0)
            ax.plot([lo,hi],[y,y],lw=6.5,color="white",zorder=4)
            ax.plot([lo,hi],[y,y],lw=3.5,color=NAVY,zorder=5,solid_capstyle="round")
            ax.scatter(med,y,marker="D",c=NAVY,s=63,ec="white",lw=1,zorder=6)
            pos=.243+.56*(y+.65)/4.8
            f.text(.048,pos+.012,name,color=c,fontweight="bold",fontsize=11.2,va="center")
            f.text(.048,pos-.024,f"{context}  ·  {len(s)}/{original[i]}",color=GREY,va="center",fontsize=9.1)
            f.text(.835,pos+.009,f"{med:.0%}",fontsize=15,fontweight="bold",va="center")
            f.text(.835,pos-.029,f"{lo:.0%} to {hi:.0%}",color=GREY,fontsize=9.4,va="center")
    f.text(.048,.093,"Diamonds show medians. Bars span the central 95% ranges from resampling whole observing periods and sky regions.",
           fontsize=9.3,fontweight="bold")
    f.text(.048,.052,"Counts show how many stars could be compared. Negative values mean the light tends to vary opposite to the prediction.",
           color=GREY,fontsize=9.3)
    finish(f,"retention")


if __name__=="__main__":
    main()
