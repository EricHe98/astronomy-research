"""Plot both components of the three predeclared Kepler-132 differences."""
from assess import read, OUT, np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def main():
    fig,(left,right) = plt.subplots(1,2,figsize=(10,4.8),gridspec_kw=dict(width_ratios=[1.28,1]))
    fig.subplots_adjust(left=.112,right=.97,wspace=.09,top=.70,bottom=.195)
    ink = "#192D42"
    fig.text(.036,.91,"Kepler-132  |  Which signals share a star?",weight="bold",size=17,color=ink)
    fig.text(.036,.835,"Position of the first transit signal minus the second, in arcseconds",size=11,color=ink)
    left.set_xlim(-1.57,.48)
    right.set_xlim(-.77,.77)
    left.set_xticks([-1.5,-1,-.5,0])
    right.set_xticks([-.6,-.3,0,.3,.6])
    left.set_title("Along the binary axis",color=ink,size=12,pad=12)
    right.set_title("Across the binary axis",color=ink,size=12,pad=12)
    for ax in [left,right]:
        ax.set_ylim(-.55,2.65)
        ax.set_yticks([2,1,0],["b − c","d − c","d − b"] if ax==left else [""]*3)
        ax.tick_params(length=0,labelcolor=ink,pad=8)
        ax.spines[:].set_visible(False)
        ax.axvline(0,ls="--",lw=1.35,color="#687B87")
        for y in [-.5,.5,1.5,2.5]:
            ax.axhline(y,color="#D9E1E9",lw=.8)
    sep = read("gates")["0.05"][0]["sep"]
    left.axvline(-sep,ls=":",lw=1.7,color="#775192")
    legend = []
    for name,lab,dy,col,mark in (("early","Q1–8",.125,"#006B70","o"),("late","Q9–17",-.125,"#BE501C","s")):
        rows = read("results_"+name)["284"]["comparisons"]
        for j,ax in enumerate([left,right]):
            for y,r in zip([2,1,0],rows):
                ax.errorbar(r["along_cross"][j],y+dy,xerr=r["errors"][j],fmt=mark,ms=6,capsize=3,
                            elinewidth=1.6,color=col,markeredgecolor="white",markeredgewidth=.8)
        legend.append(Line2D([0],[0],marker=mark,ls="",color=col,label=lab))
    legend.extend([Line2D([0],[0],ls=":",lw=2,color="#775192",label="A minus B prediction"),
                   Line2D([0],[0],ls="--",color="#687B87",label="Zero difference")])
    fig.legend(handles=legend,loc="lower center",ncol=4,frameon=False,bbox_to_anchor=(.5,.015),fontsize=10)
    fig.savefig(OUT/"kepler132.png",dpi=155,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    main()
