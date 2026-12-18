"""Orion sky stamps and a comparison of the two window choices."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.ndimage import gaussian_filter,map_coordinates
from controls import read
from images import HERE,load,native

INK="#142D43"
GRAY="#486075"
TEAL="#007868"
RED="#BE4E21"


def render(det,center):
    webb = det=="NIRCAM"
    r,im = load("F162M" if webb else "F158",det)
    axis = np.linspace(-1.45,1.45,199)
    east,north = np.meshgrid(axis[::-1],axis)
    shift = np.zeros(2) if webb else np.array(read("registration",det)["F158"]["shift"])
    x,y = center+shift
    uv = native(r,east+x,north+y)
    i,j = np.rint(native(r,x,y)).astype(int)
    uv -= [i-95,j-95]
    patch = im["data"][j-95:j+96,i-95:i+96]
    ok = np.isfinite(patch)
    if not webb:
        ok &= (im["dq"][j-95:j+96,i-95:i+96]&3)==0
    def project(a):
        return map_coordinates(gaussian_filter(a,2.65 if webb else 0.),np.moveaxis(uv[...,::-1],-1,0),order=1)
    w = project(ok.astype(float))
    return np.where(w>.94,project(np.where(ok,patch,0))/np.maximum(w,.01),np.nan)


def main():
    measurements = json.loads((HERE/"result.json").read_text())["regions"][2:]
    robustness = json.loads((HERE/"robustness.json").read_text())["regions"]
    item = measurements[1]
    assert item["identifier"]==3
    fig = plt.figure(figsize=(10,9))
    fig.text(.078,.951,"Motion in the northern Orion fingers",fontsize=20,color=INK,weight="bold")
    fig.text(.079,.914,"Region 3   /   The same patch of sky on two dates. North is up and east is left.",fontsize=11,color=GRAY)
    cmap = plt.get_cmap("inferno").copy()
    cmap.set_bad("#627184")
    for j,(det,title) in enumerate([("NIRCAM","Webb  F162M  ·  2022"),("WFI18","Roman  WFI18  ·  2026"),
                                     ("WFI16","Roman  WFI16  ·  2026")]):
        ax = fig.add_axes([.078+.288*j,.56,.268,.2978])
        d = render(det,item["center"])
        lo,hi = np.nanpercentile(d,[4,99.6])
        ax.imshow(d,cmap=cmap,origin="lower",extent=[1.45,-1.45,-1.45,1.45],vmin=lo,vmax=hi)
        ax.add_patch(plt.Circle((0,0),.20,ec="white",ls="--",lw=1.2,fill=False))
        if j:
            pt = item["detectors"][j-1]["vector"]
            ax.add_patch(plt.Circle(pt,.20,ec="#4EFFE9",lw=1.5,fill=False))
        else:
            ax.plot([1.23,.73],[-1.2,-1.2],lw=2,color="white")
            ax.text(.98,-1.095,"0.5″",ha="center",color="white",size=9)
        ax.set_title(title,color=INK,weight="bold",size=11,pad=8)
        ax.axis("off")
    fig.text(.078,.526,"Dashed circles mark the 2022 position. Solid circles show the fitted shifts. Gray pixels are masked.",color=GRAY,size=10)
    fig.text(.078,.463,"How much does the choice of fitting window matter?",fontsize=14,color=INK,weight="bold")
    ax = fig.add_axes([.132,.145,.79,.233])
    ax.axvline(0,color="#9BAEB9",lw=1.1)
    for i,(r,q) in enumerate(zip(measurements,robustness,strict=True)):
        center = np.subtract(r["center"],[26.434429308807825,-95.9])
        unit = center/np.linalg.norm(center)
        a,b = [unit@v["vector"] for v in q["variants"][:2]]
        y = 6-i
        ax.plot([a,b],[y,y],lw=2,color="#A3B2BC")
        ax.scatter([a],[y+.065],marker="o",s=52,color=TEAL,zorder=3)
        ax.scatter([b],[y-.065],marker="D",s=39,fc="white",ec=RED,lw=1.5,zorder=3)
    ax.set_xlim(-.285,.595)
    ax.set_ylim(-.64,6.65)
    ax.set_yticks(np.arange(6,-1,-1),["Region "+str(r["identifier"]) for r in measurements])
    ax.grid(axis="x",color="#DBE5EA",lw=.7)
    ax.set_axisbelow(True)
    ax.spines[["left","top","right"]].set_visible(False)
    ax.spines["bottom"].set_color("#9BAEB9")
    ax.tick_params(colors=INK,labelsize=9)
    ax.tick_params(axis="y",length=0,pad=6)
    ax.set_xlabel("Displacement away from the proposed explosion center (arcseconds)",color=INK,labelpad=7)
    ax.legend(handles=[Line2D([],[],marker="o",ls="none",color=TEAL,label="Window at historical prediction"),
                       Line2D([],[],marker="D",ls="none",mfc="white",mec=RED,label="Window at 2022 position")],
              frameon=False,loc="lower center",ncol=2,bbox_to_anchor=(.5,1.0),fontsize=10)
    fig.text(.08,.05,"Each point averages two F158 detector measurements. Region 2 changes direction when the window moves.",size=9.5,color=GRAY)
    fig.text(.08,.025,"The broader F146 images lacked usable alignment stars. A second passband could not verify the shifts.",size=9.5,color=GRAY)
    fig.savefig(HERE/"orion.png",dpi=145,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    main()
