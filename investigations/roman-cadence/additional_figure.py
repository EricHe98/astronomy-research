"""Display every usable pulse and displaced-control neighbour measurement with fixed rivals."""
from primary_figure import plt,Line2D,GOOD,MUTED,OLD,INK,EARLY
from windows import HERE,np,read
from counterpart_images import FOUR
from counterpart_maps import reference


def chart():
    fits=read("additional_results").set_index("id")
    table=read("additional_series")
    ids=read("guide").set_index("id",drop=False)
    offsets=read("additional_times").groupby("id").size()
    data={}
    for key in FOUR:
        alt=reference(ids.loc[key],"late")[2]["row"]
        q=table[table.id==key]
        data[key]=[q[q.role=="pulse"],q[q.row==alt]]
    spread=max(abs(z.measured).max() for pair in data.values() for z in pair if len(z))*1000
    span=max(abs(z.centred).max() for pair in data.values() for z in pair if len(z))*1000
    dy=max(110,10*np.ceil(.108*spread))
    dx=10*np.ceil(.110*span)
    plt.rcParams.update({"text.color":INK,"axes.labelcolor":INK,"xtick.color":MUTED,
                         "ytick.color":MUTED,"font.size":10})
    fig,axes=plt.subplots(2,4,figsize=(13.1,7.9),sharey=True,sharex=True)
    fig.subplots_adjust(left=.096,right=.974,bottom=.211,top=.737,hspace=.145,wspace=.093)
    fig.text(.035,.935,"Does each star keep time in five other Roman programmes?",weight="bold",size=19)
    fig.text(.035,.884,"Each dot is one measurement. If the prediction works, the dots should follow the rising line. A constant star should sit near zero.",size=11)
    legend=[Line2D([],[],lw=2,color=GOOD,label="Fixed prediction"),
            Line2D([],[],lw=1.6,ls="--",color=MUTED,label="Constant"),
            Line2D([],[],lw=1.5,ls=":",color=OLD,label="Opposite variation")]
    fig.legend(handles=legend,loc="center left",bbox_to_anchor=(.026,.838),ncol=3,frameon=False)
    for j,key in enumerate(FOUR):
        r=fits.loc[key]
        for i,points in enumerate(data[key]):
            ax=axes[i,j]
            ax.spines[:].set_visible(False)
            ax.set_facecolor("#f1f5f6")
            ax.grid(color="white",linewidth=1.0)
            ax.set_axisbelow(True)
            ax.set(xlim=(-dx,dx),ylim=(-dy,dy))
            ax.tick_params(length=0,pad=5)
            if i==0:
                ax.set_title(key[-5:]+"   ·   "+str(int(r.n))+" / "+str(offsets[key]),size=11.5,weight="bold",pad=11)
            if len(points):
                x,y=points.centred.values*1000,points.measured.values*1000
                u=np.array([x.min(),x.max()])
                ax.plot(u,u,lw=1.8,color=GOOD)
                ax.plot(u,-u,ls=":",lw=1.55,color=OLD)
                ax.plot(u,u*0,ls="--",lw=1.25,color=MUTED)
                ax.scatter(x,y,color=INK if not i else EARLY,s=21,alpha=.69,linewidths=.35,
                           edgecolors="white",zorder=5)
            if j==0:
                ax.set_ylabel(("Pulsing position" if not i else "Nearby alternative")+"\nMeasured change (mmag)",labelpad=8)
            if i==1:
                ax.text(.5,-.21,f"{len(points)} measurements",size=9.4,color=MUTED,ha="center",transform=ax.transAxes)
            if not i:
                label="Pass" if r.passed else ("Contradiction" if r.contradiction else "Inconclusive")
                ax.text(.045,.92,label,size=9.3,color=GOOD if r.passed else OLD,weight="bold",
                        va="center",transform=ax.transAxes,bbox=dict(facecolor="white",edgecolor="none",pad=2))
    fig.text(.535,.102,"Predicted magnitude change (mmag)",ha="center",size=11.5)
    fig.text(.035,.056,"Positive values mean fainter. Each position uses its own available dates and has a separate mean removed per detector and programme.",size=9.5)
    fig.text(.035,.027,"Counts above show usable / available exposures. The comparison star is the square on the long-visit field map. All panels use the same axes.",size=9.5,color=MUTED)
    fig.savefig(HERE/"additional-forecast.png",dpi=160)
    plt.close(fig)


if __name__=="__main__":
    chart()
