"""Plot indexed sky cutouts and the registered ratios, without model subtraction."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from scipy.ndimage import map_coordinates
from inventory import HERE,POS
from images import load
from measure import prepare


def aligned(record):
    d,_,x,y,_,matrix,_ = prepare(*load(record))
    n,e = np.mgrid[-1.25:1.251:.01,1.25:-1.251:-.01]
    q = np.stack([e-x[0,0],n-y[0,0]],axis=-1)@matrix
    outside = np.hypot(x,y)>2.2
    sky = np.nanmedian(d[outside])
    image = map_coordinates(np.nan_to_num(d-sky),q.transpose(2,0,1)[::-1],order=1)
    valid = map_coordinates(np.isfinite(d).astype(float),q.transpose(2,0,1)[::-1],order=1)
    return np.where(valid>.99,image,np.nan)


def plot():
    data = json.loads((HERE/"all.json").read_text())
    read = lambda name: json.loads((HERE/(name+".json")).read_text())
    jw = [r for r in read("webb2") if r["band"]=="F115W"]
    wfi = [r for r in read("roman2") if r["band"]=="F062"]
    fig = plt.figure(figsize=(11,6.6),facecolor="white")
    ink,blue,red = "#142f47","#007c7a","#bc5c28"
    fig.text(.047,.93,"Three Webb visits found similar brightness ratios",
             color=ink,weight="bold",size=19)
    fig.text(.047,.886,"COSMOS 5921+0638    /    Local excess light around two of the four images of a distant source",
             color="#485d6c",size=11)
    for j,(items,title,scale) in enumerate([(jw,"Webb   ·   May 2026   ·   F115W",.115),
                                            (wfi,"Roman   ·   Dec 2026   ·   F062",.09)]):
        ax = fig.add_axes([.045,.49-j*.39,.212,.35])
        cut = np.nanmedian(np.stack([aligned(r) for r in items]),axis=0)
        ax.imshow(np.arcsinh(cut/scale),origin="lower",extent=(1.25,-1.25,-1.25,1.25),
                  cmap="magma",vmin=-.45,vmax=4.2 if j==0 else 3.65)
        ax.set_axis_off()
        for (x,y),name,shift in zip(POS,"ABCD",[(.24,-.05),(.25,.1),(0,.25),(-.26,-.12)]):
            ax.add_patch(Circle((x,y),.14,color="white",lw=1,fill=False))
            ax.text(x+shift[0],y+shift[1],name,ha="center",va="center",size=10,weight="bold",color="white")
        ax.plot([1.1,.6],[-1.04,-1.04],color="white",lw=2)
        ax.text(.85,-.97,'0.5″',ha="center",color="white",size=9)
        ax.text(.955,.06,"N ↑   E ←",ha="right",transform=ax.transAxes,color="white",size=9)
        ax.set_title(title,loc="left",fontsize=10,pad=5,color=ink,weight="bold")
    ax = fig.add_axes([.455,.22,.49,.565])
    labels = []
    series = [(r["ratio"],r["ratio"]*r["log_sigma"],r["span"],"Webb  "+r["date"][:4],blue)
              for r in data["webb"]["epochs"] if r["band"]=="F115W"]
    for band in ("F062","F158"):
        for group in ("early","late"):
            d = data["roman"][band][group]
            label = band+"  "+("Oct–Nov" if group=="early" else "Dec")
            series.append((d["ratio"],d["ratio_sigma"],d["ratio_span"],label,red))
    yy = [7.2,6.2,5.2,3.7,2.7,1.2,.2]
    for y,(r,s,span,label,colour) in zip(yy,series):
        labels.append(label)
        ax.plot(span,[y+.18,y+.18],color=colour,alpha=.47,lw=3,solid_capstyle="round")
        ax.errorbar(r,y,xerr=s,color=colour,marker="o",markersize=7,capsize=4,lw=1.6)
        ax.text(1.47,y,f"{r:.2f} ± {s:.2f}",ha="right",va="center",size=10,color=ink)
    for z in (4.47,1.95):
        ax.axhline(z,color="#dce2e5",lw=.8)
    ax.axvline(1,ymax=.92,color="#879da9",ls="--",lw=1,zorder=0)
    ax.axvline(.46,ymax=.92,color="#9c8280",ls=":",lw=1.7)
    ax.text(.46,8,"Model 0.46",color="#85534a",ha="center",size=10)
    ax.text(1,8,"Equal light",color=ink,ha="center",size=10)
    ax.set_xlim(.34,1.49)
    ax.set_ylim(-.5,8.45)
    ax.set_yticks(yy,labels)
    ax.tick_params(axis="both",colors=ink,length=0,pad=6)
    ax.set_xticks([.4,.6,.8,1.,1.2,1.4])
    ax.set_xlabel("Brightness ratio C / B",color=ink,labelpad=6,size=11,weight="bold")
    for side in ("left","right","top"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#9dabb4")
    fig.text(.315,.091,"Dots and whiskers show estimates and one statistical error. Pale bars span extraction choices.",
             color=ink,size=9.5)
    fig.text(.315,.055,"Webb uses F115W. Roman groups use 2026 visits. The model predicts point-source magnification.",
             color=ink,size=9.5)
    fig.savefig(HERE/"lens.png",dpi=150)
    plt.close(fig)


if __name__=="__main__":
    plot()
