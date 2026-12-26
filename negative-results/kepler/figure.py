"""Plot the two Kepler reductions and the DR25 comparison in the same frame."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from assess import read, OUT, np


def catalog(axis):
    rows = {r["kepler_name"][-1]: r for r in read("dr25_comparison")["rows"]
            if r["kepid"] == "6021275"}
    names = ["koi_dicco_mra", "koi_dicco_mdec"]
    rot = np.array([axis, [-axis[1], axis[0]]])
    for a,b in ("bc", "dc", "db"):
        delta = [float(rows[a][k])-float(rows[b][k]) for k in names]
        var = [sum(float(rows[t][k+"_err"])**2 for t in [a,b]) for k in names]
        yield {"along_cross": rot@delta, "errors": np.sqrt((rot**2)@var)}


def main():
    fig = plt.figure(figsize=(11.5,6.25))
    left,right = [fig.add_axes([x,.236,.408,.43]) for x in [.085,.56]]
    ink, purple = "#192D42", "#775192"
    fig.text(.055,.911,"Which star dims during a transit?",weight="bold",size=19,color=ink)
    fig.text(.055,.842,"Kepler-132   /   Position of the first dip minus the second",size=12,color=ink)
    fig.text(.055,.788,"A and B mark the two stars. Diagram from Gaia, north up and east left.",size=10,color=ink)
    sky = fig.add_axes([.718,.746,.237,.204])
    xy = np.array(read("geometry_check")["284"]["vector2011"])
    sep = np.linalg.norm(xy)
    sky.plot([0,xy[0]],[0,xy[1]],color=purple,lw=1.5)
    sky.scatter([0,xy[0]],[0,xy[1]],s=[165,90],color=[ink,purple],zorder=3)
    for x,y,label in [(0,0,"A"),(*xy,"B")]:
        sky.text(x,y+.068,label,ha="center",color=ink,weight="bold")
    sky.text(xy[0]/2,-.244,f"{sep:.3f}″",ha="center",size=10,color=ink)
    sky.set(xlim=(1.04,-.18),ylim=(-.31,.26),aspect="equal")
    sky.axis("off")
    for ax,title in zip([left,right],["Along the binary axis (arcsec)","Across the binary axis (arcsec)"]):
        ax.set(xlim=(-1.65,.97),ylim=(-.55,2.60),xticks=[-1.5,-1,-.5,0,.5])
        ax.set_title(title,color=ink,size=12,pad=10)
        ax.set_yticks([2,1,0],["b − c","d − c","d − b"] if ax==left else [""]*3)
        ax.tick_params(length=0,labelcolor=ink,pad=7)
        ax.spines[:].set_visible(False)
        ax.axvline(0,ls="--",lw=1.35,color="#687B87")
        for y in [-.5,.5,1.5,2.5]:
            ax.axhline(y,color="#D9E1E9",lw=.8)
    left.axvline(-sep,ls=":",lw=1.7,color=purple)
    legend = []
    for name,lab,dy,col,mark in [("early","Q1–8",.234,"#006B70","o"),
                                  ("late","Q9–17",0,"#BE501C","s"),
                                  ("DR25","DR25",-.234,"#425469","D")]:
        rows = list(catalog(xy/sep)) if name=="DR25" else read("results_"+name)["284"]["comparisons"]
        for j,ax in enumerate([left,right]):
            for y,r in zip([2,1,0],rows,strict=True):
                ax.errorbar(r["along_cross"][j],y+dy,xerr=r["errors"][j],fmt=mark,ms=6,
                            capsize=3,elinewidth=1.5,color=col,markeredgecolor="white")
        legend.append(Line2D([0],[0],marker=mark,ls="",color=col,label=lab))
    legend.extend([Line2D([0],[0],ls=":",lw=2,color=purple,label="A minus B prediction"),
                   Line2D([0],[0],ls="--",color="#687B87",label="Same star")])
    fig.legend(handles=legend,loc="lower center",ncol=5,frameon=False,bbox_to_anchor=(.5,.085),fontsize=10)
    fig.text(.054,.054,"Bars show partial errors. New fits include a 0.05″ floor. DR25 assumes independent positions. All use Kepler data.",size=10,color=ink)
    fig.savefig(OUT/"kepler132.png",dpi=155,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    main()
