"""Field diagnostic, all eight exposures. The display is not calibrated aperture photometry."""
import json

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Circle
import numpy as np
from scipy.ndimage import map_coordinates

from census import HERE,RR

INK="#14283b"
BLUE="#006c91"
ORANGE="#bd4c14"


def image(r):
    # Display north up, east left. Use the local inverse for the small stamp only.
    with np.load(RR/"field"/(r["key"]+"_local.npz")) as z:
        a=z["data"]
    y,x=np.mgrid[-2:2:301j,2:-2:301j]
    dx,dy=np.linalg.solve(np.array(r["jac"]),np.stack([x.ravel(),y.ravel()]))
    sampled=map_coordinates(a,[dy+r["y"],dx+r["x"]],order=1).reshape(x.shape)
    return np.arcsinh(sampled/8)


def main():
    rows=json.loads((HERE/"field.json").read_text())
    fig=plt.figure(figsize=(12.6,5.9),facecolor="white")
    fig.text(.04,.925,"The bright core is still there",weight="bold",size=21,color=INK)
    fig.text(.04,.856,"OGLE-LMC-RRLYR-12302   /   Roman F146   /   Four exposures per date, same intensity scale",
             size=12,color="#445666")
    axes=[fig.add_axes([.04+i*.319,.22,.27,.58]) for i in range(3)]
    zoom=axes[-1]
    for ax,prefix,title,col,mark in zip(axes,["r01041","r01008"],["18 October","24 October"],
                                     [BLUE,ORANGE],["o","^"]):
        group=[v for v in rows if v["key"].startswith(prefix)]
        s=np.nanmedian([image(v) for v in group],axis=0)
        ax.imshow(s,origin="lower",extent=[2,-2,-2,2],cmap="magma",vmin=0,vmax=np.arcsinh(330/8))
        ax.add_patch(Circle((0,0),.35,fill=False,ec="white",lw=1.2,ls=(0,(3,2))))
        ax.plot([1.75,.75],[-1.68,-1.68],lw=2,color="white")
        ax.text(.67,-1.72,"1″",ha="left",color="white",size=10)
        ax.set_axis_off()
        ax.text(.04,.95,title,transform=ax.transAxes,va="top",color="white",size=12,weight="bold")
        ax.text(.96,.055,"N ↑   E ←",transform=ax.transAxes,ha="right",color="white",size=9)
        ax.text(.5,-.105,f"Mean fitted flux   {np.mean([v['flux'] for v in group])/1000:.2f} µJy",
                ha="center",transform=ax.transAxes,size=12,weight="bold",color=col)
        zoom.scatter([v["east"] for v in group],[v["north"] for v in group],s=43,
                     c=col,marker=mark,label=title,alpha=.85,zorder=4,lw=.6,edgecolors="white")
    zoom.set_xlim(.42,-.42)
    zoom.set_ylim(-.42,.42)
    zoom.set_aspect("equal")
    zoom.add_patch(Circle((0,0),.35,fill=False,ec="#667988",ls=(0,(3,2))))
    zoom.set_xticks([.3,0,-.3])
    zoom.set_yticks([-.3,0,.3])
    zoom.tick_params(labelsize=9,colors=INK,length=2)
    zoom.set_facecolor("#f1f5f7")
    for spine in zoom.spines.values():
        spine.set_visible(False)
    zoom.scatter(0,0,s=86,c=INK,marker="+",lw=1.5)
    zoom.text(.015,-.045,"optical position",ha="center",va="top",size=9,color=INK)
    zoom.text(.40,.39,"Fitted positions",color=INK,va="top",size=12,weight="bold")
    zoom.text(.33,.08,"18 Oct",color=BLUE,ha="left",size=10,weight="bold")
    zoom.text(-.10,.23,"24 Oct",color=ORANGE,ha="left",size=10,weight="bold")
    zoom.set_xlabel("East offset (arcsec)",fontsize=10,color=INK)
    zoom.set_ylabel("North offset (arcsec)",fontsize=10,color=INK)
    fig.text(.04,.045,"The dashed circle marks the 0.35″ search radius. Images include flagged pixels. Several stars may contribute to the core.",
             size=10.5,color="#445666")
    fig.savefig(HERE/"field.png",dpi=145)
    plt.close(fig)


if __name__=="__main__":
    main()
