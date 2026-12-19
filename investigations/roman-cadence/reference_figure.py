"""Show all choices for all full-window repeats and the limiting positive control."""
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch,Circle
from windows import HERE,read,pd,np

INK="#193448"
TEAL="#137779"
GREY="#687a89"
RED="#a63b22"
PALETTE=[TEAL,"#e9b85a","#d66543","#655493","#c4cdd1"]
LIMIT="OGLE-LMC-DSCT-08156"


def trace(ax,fig):
    q=read("reference_stars").query("repeat").sort_values(["selected","id"],ascending=[False,True])
    assert q.id.is_unique
    enc=dict(S=0,F=1,C=2,R=3,M=4,A=4)
    z=np.array([[enc[v] for v in code] for code in q.trace])
    j=q.id.to_list().index(LIMIT)
    ax.imshow(z,cmap=ListedColormap(PALETTE),vmin=-.5,vmax=4.5,aspect="auto",
              interpolation="nearest",extent=(-.5,647.5,len(q)-.5,-.5))
    for x in np.arange(108,648,108):
        ax.axvline(x-.5,color="white",lw=.65,alpha=.85)
    ax.set(xticks=[0,108,216,324,432,540,647],yticks=[],xlabel="Exposure chosen as reference  ·  zero-based index")
    ax.annotate("08156",xy=(-.01,j),xytext=(-.026,j),xycoords=("axes fraction","data"),
                textcoords=("axes fraction","data"),ha="right",va="center",fontsize=10,color=INK,weight="bold")
    ax.plot(-.011,j,">",transform=ax.get_yaxis_transform(),ms=7,color=INK,clip_on=False)
    ax.set_ylabel(f"{len(q)} repeated primary positions",labelpad=71)
    ax.spines[:].set_visible(False)
    fig.legend([Patch(facecolor=c) for c in PALETTE],
               ["Selected","Flag or bad flux","Closer star","Outside 0.35″","Missing or ambiguous"],
               loc="upper left",bbox_to_anchor=(.126,.892),frameon=False,ncol=5,
               fontsize=9.3,handlelength=1.1,columnspacing=1.35)
    return q.loc[q.id==LIMIT,"selected"].item()


def data():
    q=read("targets").query("id==@LIMIT").iloc[0]
    stars=read("positions").query("id==@LIMIT").iloc[0]
    points=[]
    for visit in ["early","late"]:
        f=pd.concat([read("stars_"+visit),read("neighbours_"+visit)],ignore_index=True)
        z=f[f.id.eq(LIMIT)&f.ra.notna()].copy()
        z["east"]=(z.ra-q.ra)*3600*np.cos(np.deg2rad(q.dec))
        z["north"]=(z.dec-q.dec)*3600
        z["timed"]=z.row.eq(stars[visit+"_best_row"])
        points.append(z)
    return points


def diagram(ax,points):
    a,b=points
    ax.add_patch(Circle((0,0),.35,ls="--",ec=GREY,fc="#eff5f7",lw=1.15))
    ax.plot(0,0,"+",c=INK,ms=11,mew=1.6,zorder=4)
    ax.scatter(a.east,a.north,color="#a3b0bc",s=17,marker="o")
    ax.scatter(b.east,b.north,color="#a3b0bc",s=20,marker="x")
    close=a[a.role.eq("target")].iloc[0]
    p=a[a.timed].iloc[0]
    q=b[b.timed].iloc[0]
    ax.plot(close.east,close.north,"o",ms=9,mec=RED,mfc="white",mew=2)
    ax.plot(p.east,p.north,"o",ms=12,mec=TEAL,mfc="white",mew=2.1)
    ax.plot(q.east,q.north,"x",ms=8,mec=INK,mew=1.7)
    for note,v,textpos,col in [("Closest clean star\non the short visit",close,(-.17,.375),RED),
        ("Pulse on\nboth visits",p,(.475,-.425),TEAL)]:
        ax.annotate(note,(v.east,v.north),xytext=textpos,ha="left",va="center",color=col,
                    fontsize=9.7,weight="bold",arrowprops=dict(arrowstyle="-",color=col,shrinkB=7))
    ax.text(-.035,-.05,"OGLE",color=INK,size=9,ha="left",va="top")
    ax.set(xlim=(.56,-.56),ylim=(-.56,.56),xticks=[.5,.25,0,-.25,-.5],yticks=[-.5,-.25,0,.25,.5],
           xlabel="East (arcsec)",ylabel="North (arcsec)",aspect="equal")
    ax.set_title("Where is the variable?",loc="left",size=12,weight="bold",color=INK,pad=11)


def bars(ax,points):
    a,b=points
    stars=[a[a.role.eq("target")].iloc[0],a[a.timed].iloc[0],b[b.timed].iloc[0]]
    colors=[RED,TEAL,TEAL]
    ax.set_axisbelow(True)
    ax.grid(axis="x",color="#dce4e7",lw=.8)
    ax.axvline(0,color=GREY,lw=.8)
    for j,v in enumerate(stars):
        for key,offset,marker in (("primary",-.14,"o"),("second",.14,"D")):
            ax.errorbar(v[key]*1000,j+offset,xerr=v[key+"_err"]*1000,fmt=marker,color=colors[j],
                        markersize=6,capsize=3,markerfacecolor=colors[j] if key=="primary" else "white",
                        markeredgewidth=1.4,lw=1.45)
    ax.set(xlim=(-9,80),ylim=(2.52,-.52),yticks=range(3),
           yticklabels=["Short visit\nClosest clean star","Short visit\nPulse position","Long visit\nPulse position"],
           xlabel="Semiamplitude (millimagnitudes)")
    for t,c in zip(ax.get_yticklabels(),colors):
        t.set_color(c)
    ax.spines[:].set_visible(False)
    ax.tick_params(axis="y",length=0)
    ax.set_title("How strong are the two pulses?",loc="left",size=12,color=INK,weight="bold",pad=11)
    ax.text(.015,.735,"●  Main pulse      ◇  Second pulse",size=9.3,color=INK,transform=ax.transAxes)


def figure():
    plt.rcParams.update({"axes.labelcolor":INK,"xtick.color":INK,"ytick.color":INK,"font.size":10})
    fig=plt.figure(figsize=(11.2,10.1),facecolor="white")
    fig.text(.04,.957,"A different starting image can change which star we follow",color=INK,size=17,weight="bold")
    fig.text(.04,.925,"Each row is one star with a repeatable pulse position and full long coverage. Each column is one possible starting image.",
             color=INK,size=10)
    n=trace(fig.add_axes([.135,.570,.827,.279]),fig)
    fig.text(.04,.460,"The missed control  ·  OGLE-LMC-DSCT-08156",size=14,weight="bold",color=INK)
    fig.text(.04,.425,f"The first long exposure flagged the pulsating star. The original rule would select it on {n} of 648 exposures.",size=10.2,color=INK)
    pts=data()
    diagram(fig.add_axes([.07,.118,.31,.244]),pts)
    bars(fig.add_axes([.572,.118,.38,.244]),pts)
    fig.text(.04,.040,"Left  ·  Catalogue positions relative to OGLE. The dashed circle is the original matching radius. The ring and cross overlap.",size=9.4,color=GREY)
    fig.text(.04,.019,"Right  ·  Bars show the original time-block and comparison error scales. No clean star qualified on the first long exposure.",size=9.4,color=GREY)
    fig.savefig(HERE/"reference.png",dpi=160)
    plt.close(fig)


if __name__=="__main__":
    figure()
