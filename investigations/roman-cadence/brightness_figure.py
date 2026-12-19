"""Show both brightness estimates, failed pairs and the actual catalogue geometry."""
from primary_figure import plt,INK,OLD,EARLY,GOOD,MUTED,Line2D
from windows import read,HERE,np,pd


def geometry():
    q=read("brightness").query("status!='same'").merge(read("guide")[["id","ra","dec","late_ra","late_dec"]],
                                                       on="id",validate="one_to_one")
    return q.sort_values(["both","id"],ascending=[False,True])


def map_field(ax,a,stars):
    p=stars[stars.id.eq(a.id)].dropna(subset=["row"]).copy()
    p["x"]=(p.ra-a.ra)*np.cos(np.deg2rad(a.dec))*3600
    p["y"]=(p.dec-a.dec)*3600
    ax.scatter(p.x,p.y,s=14,c="#b1c1ca")
    nearest=p[p.row.eq(a.late_wide)].iloc[0]
    pulse=p[p.row.eq(a.late_pulse)].iloc[0]
    ax.plot(0,0,marker="+",color=INK,ms=13,mew=1.7)
    ax.plot(nearest.x,nearest.y,"s",mec=OLD,mfc="none",ms=10,mew=1.6)
    ax.plot(pulse.x,pulse.y,"o",mec=GOOD,mfc="none",ms=12,mew=2.1)
    ax.set(xlim=(1,-1),ylim=(-1,1),aspect="equal",xticks=[.75,0,-.75],yticks=[-.75,0,.75])
    ax.tick_params(labelsize=8.4,length=2)
    ax.set_title(f"{a.id[-5:]}    {a.separation:.2f}″ apart",fontsize=10,weight="bold",loc="left",pad=6)
    ax.set_facecolor("#f4f8fa")
    for sp in ax.spines.values():
        sp.set_color("#c1d0d5")


def figure():
    p=geometry()
    assert len(p)==12 and p.both.sum()==10
    plt.rcParams.update({"text.color":INK,"axes.labelcolor":INK,"xtick.color":MUTED,"ytick.color":MUTED,"font.size":10})
    fig=plt.figure(figsize=(11.6,10),facecolor="white")
    fig.text(.042,.952,"How much does it matter which star we measure?",weight="bold",size=18)
    fig.text(.042,.917,"Using the closest well-measured star instead of the one that pulses changes the assigned brightness in either direction.",size=10.6)
    fig.text(.042,.883,"OGLE ID",weight="bold")
    fig.text(.159,.883,"Closer star brighter    ←     Difference in F146 magnitude     →    Closer star fainter",weight="bold",size=10)
    fig.text(.771,.883,"Short visit comparison",weight="bold",size=10)
    ax=fig.add_axes([.15,.417,.591,.45])
    ax.set(ylim=(11.5,-.5),xlim=(-1.72,.45),yticks=[],xticks=np.arange(-1.5,.41,.25))
    ax.spines[:].set_visible(False)
    for x in [-.34,0,.34]:
        ax.axvline(x,color=INK if x==0 else "#ac7342",ls="-" if x==0 else "--",lw=1.)
    for j,a in enumerate(p.itertuples()):
        if not a.both or not j%2:
            ax.axhspan(j-.5,j+.5,xmin=-.19,xmax=1.37,clip_on=False,lw=0,zorder=-4,
                       color="#fdefdf" if not a.both else "#f1f6f7")
        ax.text(-.18,j,a.id[-5:],family="monospace",transform=ax.get_yaxis_transform(),va="center",size=10.5)
        ax.errorbar(a.late_delta,j-.16,xerr=a.late_scale,color=GOOD,fmt="o",capsize=3,ms=5,mew=1.4)
        if np.isfinite(a.early_delta):
            ok=a.status=="paired"
            ax.errorbar(a.early_delta,j+.16,xerr=a.early_scale,color=EARLY if ok else OLD,
                        fmt="D" if ok else "x",mfc="white",capsize=3,ms=5,mew=1.4)
        note=("Pulse uncertain" if not a.both else "Rival absent" if a.status=="missing" else
              f"Only {int(a.early_n)} pairs" if a.status=="coverage" else
              "Different detector" if a.late_det!=a.early_det else "Same detector")
        ax.text(1.05,j,note,transform=ax.get_yaxis_transform(),va="center",color=MUTED if a.measurable and a.both else OLD)
    handles=[Line2D([],[],marker=m,ms=6,lw=1.4,color=c,mfc="white" if c==EARLY else c)
             for m,c in [("o",GOOD),("D",EARLY),("x",OLD)]]
    handles.append(Line2D([],[],color="#ac7342",ls="--"))
    fig.legend(handles,["Long visit","Short visit","Short visit below coverage cut","Illustrative ±0.34 mag shift"],
               frameon=False,ncol=4,loc="upper left",bbox_to_anchor=(.033,.383),columnspacing=2.,fontsize=9.6)
    fig.text(.042,.327,"The three largest reliable contrasts and the limiting case",size=13,weight="bold")
    stars=pd.concat([read(k+"_late") for k in ("stars","neighbours")],ignore_index=True)
    for j,suffix in enumerate(("08383","08670","08888","08776")):
        a=p[p.id.str.endswith(suffix)].iloc[0]
        axis=fig.add_axes([.06+.238*j,.101,.163,.178])
        map_field(axis,a,stars)
        if j:
            axis.set_yticklabels([])
        else:
            axis.set_ylabel("North (arcsec)",size=9)
    fig.text(.042,.053,"Catalogue positions  ·  East to the left in arcsec. The plus marks OGLE, the orange square the nearest eligible row and the green circle the pulse.",size=9,color=INK)
    fig.text(.042,.028,"Bars include 108-frame groups, estimator choice and observed differences between visits. The two bottom rows failed the pointing test.",size=9,color=MUTED)
    fig.savefig(HERE/"brightness.png",dpi=155)
    plt.close(fig)


if __name__=="__main__":
    figure()
