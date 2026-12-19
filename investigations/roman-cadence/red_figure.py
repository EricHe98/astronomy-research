"""Show resolved controls, both populations, instrumental errors and the conditional neighbour model."""
from primary_figure import plt,Line2D,GOOD,MUTED,OLD,INK,EARLY
from windows import HERE,read,np
from counterpart_images import FOUR


def draw():
    q=read("intensity")
    r=read("red_results").set_index("id").loc[FOUR]
    fig=plt.figure(figsize=(11.9,8.8),facecolor="white")
    plt.rcParams.update({"text.color":INK,"xtick.color":MUTED,"ytick.color":MUTED,"axes.labelcolor":INK,"font.size":10})
    fig.text(.033,.946,"Would steady light make the pulse look smaller?",weight="bold",size=18.5)
    fig.text(.033,.903,"The same change in light makes a smaller percentage difference when a constant neighbour is included.",size=11)
    fig.text(.035,.849,"A    How the four compare with 52 named stars at small offsets",size=12.5,weight="bold")
    for j,(key,label) in enumerate([("relative","Ratio of pulse fractions"),("variable","Ratio of changing fluxes")]):
        ax=fig.add_axes([.086+j*.48,.588,.379,.205])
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
    fig.text(.033,.514,"Dashed lines show medians. Each grey dot is one star. The right panel uses separate flux units in each band, with magnitude 20 set to one.",size=9.3)
    fig.text(.035,.455,"B    An independent Roman measurement closer in colour to the ground observations",size=12.5,weight="bold")
    ax=fig.add_axes([.087,.165,.875,.219])
    x=np.arange(4)
    handles=[]
    for k,e,shift,c,symbol,label in [("ground","ground_err",-.18,INK,"o","OGLE I"),
                ("amplitude","scale",0,GOOD,"D","Roman F087"),
                ("blend","blend_error",.18,OLD,"s","F087 if all the neighbour’s light entered")]:
        artist=ax.errorbar(x+shift,r[k]*100,yerr=r[e]*100,fmt=symbol,color=c,ms=6,capsize=3,label=label)
        handles.append(artist)
    ax.set(xticks=x,xticklabels=[k[-5:] for k in FOUR],ylabel="Pulse semiamplitude\n(% of mean flux)",xlim=(-.5,3.5))
    ax.set_ylim(bottom=min(ax.get_ylim()[0],0))
    ax.tick_params(length=0,pad=6)
    ax.grid(axis="y",alpha=.23)
    ax.spines[:].set_visible(False)
    ax.legend(handles=handles,loc="lower left",bbox_to_anchor=(-.01,1.01),frameon=False,ncol=3,fontsize=9.7)
    fig.text(.033,.094,"Bars include measurement and repeatability errors. A missing bar means the scale could not be measured. The bands differ.",size=9.3)
    fig.text(.033,.061,"The square adds a constant source at the marked neighbour’s mean brightness. Real ground images can mix more than two stars.",size=9.4)
    fig.text(.033,.028,"The comparison also tests 20% and 40% changes between filters or years. These assumptions are separate from the measurement bars.",size=9.3,color=MUTED)
    fig.savefig(HERE/"dilution.png",dpi=165)
    plt.close(fig)


if __name__=="__main__":
    draw()
