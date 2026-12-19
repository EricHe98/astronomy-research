"""One worked identification beside the case where detector flags change the answer."""
from matplotlib.colors import AsinhNorm
from matplotlib.patches import Circle,Rectangle
from counterpart_fields import cube,coords
from primary_figure import plt,INK,GOOD,OLD,MUTED
from sky import E,N,PIX
from windows import HERE,read,np


def draw():
    q=read("cross_identifications").set_index("id",drop=False)
    ids=["OGLE-LMC-DSCT-"+k for k in ("08589","08525")]
    records=read("counterpart_displaced_late").query("model=='field' and not jump").set_index("id")
    grid=[("late",False,0),("late",False,2),("early",False,2),("early",True,2)]
    panels={(k,j):cube(q.loc[k],v,jump)[which] for k in ids for j,(v,jump,which) in enumerate(grid)}
    mx=max(np.nanmax(panel) for (k,j),panel in panels.items() if j>0)
    field=max(np.nanmax(panels[k,0]) for k in ids)
    cm=[plt.get_cmap(s).copy() for s in ["gray","inferno"]]
    for cmap in cm:
        cmap.set_bad("#8296a3")
    norm=[AsinhNorm(linear_width=field*.008,vmin=0,vmax=field),
          AsinhNorm(linear_width=mx*.1,vmin=0,vmax=mx)]
    plt.rcParams.update({"font.size":10,"text.color":INK,"axes.labelcolor":INK})
    fig=plt.figure(figsize=(11.2,7.2),facecolor="white")
    fig.text(.035,.92,"Which star is keeping time?",size=21,weight="bold")
    fig.text(.036,.866,"The first image shows the stars. The other three show only the light that changes at the known rhythm.",size=11)
    fig.text(.036,.823,"Follow the ring and the square. The last column restores pixels flagged for a sudden jump.",size=10.6)
    ext=[E.max()+PIX/2,E.min()-PIX/2,N.min()-PIX/2,N.max()+PIX/2]
    labels=["Roman field","21 hours","7 hours","7 hours · pixels restored"]
    w=.184
    scale=.98
    for i,k in enumerate(ids):
        a=q.loc[k]
        alt=records.loc[k]
        y=.472-.307*i
        fig.text(.033,y+.220,k[-5:],size=13.5,weight="bold")
        fig.text(.033,y+.178,f"{a.period_h*60:.1f} minutes",size=10.5)
        fig.text(.033,y+.122,a.assessment.capitalize(),weight="bold",color=GOOD if i==0 else OLD,size=11)
        fig.text(.033,y+.048,["The same spot\non two detectors","The peak moves\nto the square"][i],size=9.5,color=MUTED,linespacing=1.32)
        for j in range(4):
            x=.198+.195*j
            if i==0:
                fig.text(x+w/2,.778,labels[j],size=10.4,ha="center",weight="bold")
            ax=fig.add_axes([x,y,w,w*11.2/7.2])
            ax.imshow(panels[k,j],extent=ext,interpolation="nearest",origin="lower",
                            norm=norm[int(j>0)],cmap=cm[int(j>0)])
            ax.set(xlim=(scale,-scale),ylim=(-scale,scale),xticks=[],yticks=[])
            ax.spines[:].set_visible(False)
            # Use identical sky marks in both visits and retain the competing star's unmasked centre.
            for width,col in [(2.3,"#131c23"),(1.38,"#58ffed")]:
                ax.add_patch(Circle((0,0),.162,lw=width,ec=col,fc="none"))
            for width,col in [(2.3,"#131c23"),(1.38,"#ffe67a")]:
                ax.add_patch(Rectangle((alt.east-.152,alt.north-.152),.304,.304,lw=width,ec=col,fc="none"))
            if not j:
                ax.plot([.84,.34],[-.82,-.82],lw=1.6,c="white")
                ax.text(.59,-.765,"0.5″",size=8.4,color="white",ha="center")
                ax.plot(*coords(a,a.ra,a.dec),marker="+",ms=8,color="#fc8add",mew=1.5)
    fig.text(.035,.109,"Ring  ·  proposed star          Square  ·  nearby star          Pink plus  ·  ground position          Blue-grey  ·  missing data",weight="bold",size=9.4)
    fig.text(.035,.066,"North up, east left. The same two sky positions are marked across each row. The six pulse images share one brightness scale.",size=9.3)
    fig.text(.035,.027,f"Roman WFI F146, November 2026. Brighter colours mean larger pulse amplitude (0–{mx:.2f} DN/s, asinh stretch). OGLE periods and our Roman positions.",size=8.8,color=MUTED)
    fig.savefig(HERE/"which-star.png",dpi=145)
    plt.close(fig)


if __name__=="__main__":
    draw()
