"""Show resolved controls, both populations, instrumental errors and the conditional neighbour model."""
from primary_figure import plt,Line2D,GOOD,MUTED,OLD,INK,EARLY
from windows import HERE,read,np
from counterpart_images import FOUR


def draw():
    q=read("intensity")
    r=read("red_results").set_index("id").loc[FOUR]
    fig=plt.figure(figsize=(12.6,10.1),facecolor="white")
    plt.rcParams.update({"text.color":INK,"xtick.color":MUTED,"ytick.color":MUTED,"axes.labelcolor":INK,"font.size":10})
    fig.text(.033,.946,"Would steady light make the pulse look smaller?",weight="bold",size=18.5)
    fig.text(.033,.903,"The same change in light makes a smaller percentage difference when a constant neighbour is included.",size=11)
    fig.text(.035,.854,"A    How the four compare with 52 named stars at small offsets",size=12.5,weight="bold")
    for j,(key,label) in enumerate([("relative","Ratio of pulse fractions"),("variable","Ratio of changing fluxes")]):
        ax=fig.add_axes([.086+j*.48,.600,.379,.206])
        g=q[q.control]
        values=g[key]
        ax.scatter(values,np.full(len(g),4)+.18*np.sin(np.arange(len(g))*17),s=15,lw=0,alpha=.6,color=MUTED)
        ax.axvline(values.median(),color=MUTED,ls="--",lw=1.4)
        for i,k in enumerate(FOUR):
            a=q[q.id==k].iloc[0]
            ax.errorbar(a[key],3-i,xerr=a[key+"_error"],fmt="o",ms=6,capsize=3,color=GOOD)
        ax.set(yticks=range(5),yticklabels=[k[-5:] for k in FOUR[::-1]]+["Named"],ylim=(-.55,4.55))
        ax.set_title(label+"   ·   I / F146",loc="left",size=10.4)
        ax.set_xlim(left=0)
        ax.grid(axis="x",alpha=.18)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0,pad=5)
    fig.text(.033,.533,"Dashed lines show medians. Each grey dot is one star. The right panel uses separate flux units in each band, with magnitude 20 set to one.",size=9.3)
    fig.text(.035,.479,"B    The closer colour comparison is inconclusive for all four stars",size=12.5,weight="bold")
    fig.text(.035,.441,"All values below are percentages of mean light. A red-band fit can look precise until a whole detector or date is removed.",size=10)
    drops=read("red_omissions").query("role=='pulse'")
    for x,label in [(.035,"Star"),(.137,"Ground I"),(.265,"F087 fit"),(.37,"With neighbour"),(.519,"No fit")]:
        fig.text(x,.389,label,size=9.8,weight="bold")
    fig.text(.758,.389,"F087 fits with one group left out",ha="center",size=10,weight="bold")
    ax=fig.add_axes([.613,.165,.34,.205])
    ax.set_xscale("log")
    ax.set(yticks=[],ylim=(-.5,3.5),xlim=(5,350))
    ax.set_xticks([5,10,20,50,100,300],["5%","10%","20%","50%","100%","300%"])
    ax.tick_params(which="minor",bottom=False)
    ax.grid(axis="x",alpha=.23)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6,labelsize=9)
    for i,k in enumerate(FOUR):
        z=r.loc[k]
        y=.165+.205*(3.5-i)/4
        q=drops[drops.id==k]
        for x,label in [(.035,k[-5:]),(.137,f"{100*z.ground:.1f} ± {100*z.ground_err:.1f}"),
                        (.265,f"{100*z.amplitude:.1f}"),(.37,f"{100*z.blend:.1f}"),(.519,str((~q.fit).sum()))]:
            fig.text(x,y,label,va="center",size=10.3,weight="bold" if x==.035 else "normal",
                     color=GOOD if x==.265 else (OLD if x==.37 else INK))
        p=q[q.fit]
        ax.scatter(100*p.amplitude,3-i+.20*np.sin(np.arange(len(p))*11),s=24,lw=.35,
                   edgecolor="white",color=MUTED,alpha=.83,zorder=2)
        ax.scatter(z.amplitude*100,3-i,s=55,color=GOOD,marker="D",edgecolor="white",zorder=3)
    fig.text(.035,.119,"The neighbour column adds all the comparison star’s light as a constant. Neither red-band column has a reliable uncertainty.",size=9.4)
    fig.text(.035,.077,"Diamonds show the full fit. Each grey dot drops one detector, programme or date. “No fit” counts omissions that cannot determine a pulse.",size=9.3)
    fig.text(.035,.037,"The horizontal scale is logarithmic. Fits above 100% are unstable and have no reliable physical interpretation.",size=9.4,color=MUTED)
    fig.savefig(HERE/"dilution.png",dpi=165)
    plt.close(fig)


if __name__=="__main__":
    draw()
