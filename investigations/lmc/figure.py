"""Render registered sky images and the held-out photometry from the public data."""
import json
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import AsinhNorm
from scipy.ndimage import gaussian_filter,map_coordinates
from field import xy
from frames import HERE,load
from validation import reference

CURRENT = "#006F72"
OLD = "#AC4F1E"
INK = "#1D3047"


def images(sky,table):
    r = table["primary"]
    norm = r["radii"]["2.1"]["correction"]
    shifts = r["shifts"]
    roles = [j["role"] for j in json.loads((HERE/"selection.json").read_text())["jobs"]]
    grid = np.linspace(-.87,.87,117)
    e,n = np.meshgrid(grid[::-1],grid)
    co = np.stack([e,n],axis=-1)+sky[:2].mean(0)
    values = []
    for (meta,d,q,_),s,scale in zip(load("extra"),shifts,norm,strict=True):
        coord = np.moveaxis((xy(meta,co)+s)[...,::-1],-1,0)
        good = ((q&3)==0)&np.isfinite(d)
        def render(z):
            return map_coordinates(gaussian_filter(z,.8),coord,order=1,mode="nearest")
        den = render(good.astype(float))
        values.append(np.where(den>.97,render(np.where(good,d,0.))/np.maximum(den,.01)/scale,np.nan))
    stacks = []
    for tag in ("baseline","primary","secondary"):
        c = np.array(values)[np.array(roles)==tag]
        ok = np.isfinite(c).sum(0)>=len(c)/2
        z = np.full_like(e,np.nan)
        z[ok] = np.nanmedian(c[:,ok],axis=0)
        stacks.append(z)
    return [stacks[0],stacks[0]-stacks[1],stacks[0]-stacks[2]]


def main():
    sky = reference()
    offset = (sky[:2]-sky[:2].mean(0))*[-1,1]
    extra = json.loads((HERE/"extra.json").read_text())
    original = json.loads((HERE/"validation.json").read_text())
    stamps = images(sky,extra)
    fig = plt.figure(figsize=(10,7.5),facecolor="white")
    fig.text(.057,.943,"Which star dims in OGLE-LMC-ECL-31706?",color=INK,size=18,weight="bold")
    fig.text(.058,.899,"Roman F146   /   29–30 November 2026   /   North up, east left",color=INK,size=11)
    for j,(data,label) in enumerate(zip(stamps,["Outside eclipse","Light lost in primary","Light lost in secondary"])):
        ax = fig.add_axes([.05+.309*j,.49,.282,.323])
        cmap = plt.get_cmap("magma" if j==0 else "inferno").copy()
        cmap.set_bad("#566071")
        ax.imshow(data,extent=[-.87,.87,-.87,.87],origin="lower",cmap=cmap,
                  norm=AsinhNorm(linear_width=7,vmin=1,vmax=85) if j==0 else plt.Normalize(-2,19))
        for (x,y),name,col in zip(offset,["A","B"],["#89FFF4","#FFBC8B"]):
            ax.add_patch(plt.Circle((x,y),.208,fc="none",ec=col,lw=1.25))
            ax.text(x-.27,y+.16,name,ha="right",va="center",weight="bold",color=col,size=12)
        ax.set_title(label,size=11,pad=9,color=INK,weight="bold")
        ax.axis("off")
        if j==0:
            ax.plot([-.75,-.25],[-.72,-.72],lw=2,color="white")
            ax.text(-.5,-.66,"0.5″",ha="center",size=9,color="white")
    ax = fig.add_axes([.103,.111,.836,.277])
    for row,fill in [(original,False),(extra,True)]:
        tab = row["primary"]
        ph = (np.array(tab["phase"])[:,0]+.35)%1-.35
        z = tab["radii"]["2.1"]
        f = np.array(z["light"],float)
        baseline = np.array(extra["primary"]["radii"]["2.1"]["high"])
        for k,col,marker in [(1,OLD,"s"),(0,CURRENT,"o")]:
            ax.scatter(ph,f[:,k]/baseline[k],marker=marker,s=21 if fill else 16,
                       edgecolors=col,linewidths=.9,c=col if fill else "none",alpha=.95 if fill else .56)
    ax.set(xlim=(-.35,.65),ylim=(.57,1.095),xticks=np.arange(-.3,.61,.1),
           xlabel="Orbital phase   (one cycle = 0.97173 days)",ylabel="Relative flux")
    for x,t in [(0,"Primary"),(.5,"Secondary")]:
        ax.axvline(x,ls=":",color="#A8B6BF",zorder=-1)
        ax.text(x,.592,t,ha="center",color=INK,size=9)
    ax.grid(axis="y",lw=.65,color="#DEE6EC")
    ax.set_axisbelow(True)
    ax.spines[["top","right"]].set_visible(False)
    ax.spines[["left","bottom"]].set_color("#9EABB7")
    ax.tick_params(colors=INK,labelsize=9)
    ax.legend(handles=[Line2D([],[],marker=m,c=c,linestyle="none",label=t) for c,m,t in
                       [(CURRENT,"o","A   Near updated position"),(OLD,"s","B   Near 2016 position")]],
              loc="lower center",bbox_to_anchor=(.5,1.01),ncol=2,frameon=False,fontsize=10)
    fig.text(.105,.016,"Open symbols show usable samples from the first test. Filled symbols show the separate sample away from the bad pixel.",
             color=INK,size=9)
    fig.savefig(HERE/"eclipses.png",dpi=165,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    main()
