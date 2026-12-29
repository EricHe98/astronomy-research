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
    fig = plt.figure(figsize=(10,12.35))
    fig.text(.078,.958,"Can we follow the same patch of glowing gas?",fontsize=18,color=INK,weight="bold")
    fig.text(.079,.927,"Orion   /   Webb and Roman   /   Same sky area in each row, north up and east left.",fontsize=11,color=GRAY)
    cmap = plt.get_cmap("inferno").copy()
    cmap.set_bad("#627184")
    for row,(item,label) in enumerate(zip(measurements[:2],["2  /  conflicting matches","3  /  consistent matches"])):
        y = .676 - row*.237
        fig.text(.079,y+.208,"Region "+label,size=11.5,color=INK,weight="bold")
        for j,(det,title) in enumerate([("NIRCAM","Webb F162M · 2022"),("WFI18","Roman WFI18 · 2026"),
                                         ("WFI16","Roman WFI16 · 2026")]):
            ax = fig.add_axes([.078+.288*j,y,.264,.198])
            d = render(det,item["center"])
            lo,mid,hi = np.nanpercentile(d,[10,50,90])
            ax.imshow((d-mid)/(hi-lo),cmap=cmap,origin="lower",extent=[1.45,-1.45,-1.45,1.45],vmin=-.65,vmax=1.25)
            ax.add_patch(plt.Circle((0,0),.20,ec="white",ls="--",lw=1.2,fill=False))
            if j:
                pt = item["detectors"][j-1]["vector"]
                ax.add_patch(plt.Circle(pt,.20,ec="#4EFFE9",lw=1.5,fill=False))
                alternative = robustness[row]["variants"][1]["vector"]
                ax.plot(*alternative,marker="+",color="white",mew=1.8,ms=10)
            else:
                ax.plot([1.23,.73],[-1.2,-1.2],lw=2,color="white")
                ax.text(.98,-1.095,"0.5″",ha="center",color="white",size=9)
            ax.text(.037,.91,title,transform=ax.transAxes,color="white",size=9,
                    bbox=dict(boxstyle="round,pad=.24",fc="#142D43",ec="none",alpha=.90))
            ax.axis("off")
    fig.text(.078,.415,"Dashed circle = earlier position. Cyan = first fit. Cross = mean alternative match. Grey = masked.",color=GRAY,size=10)
    fig.text(.078,.394,"All stamps show local contrast on a common normalized scale. Compare positions and shapes only.",color=GRAY,size=10)
    fig.text(.078,.355,"How much does the choice of fitting window matter?",fontsize=14,color=INK,weight="bold")
    ax = fig.add_axes([.132,.118,.79,.18])
    ax.axvline(0,color="#9BAEB9",lw=1.1)
    for i,(r,q) in enumerate(zip(measurements,robustness,strict=True)):
        center = np.subtract(r["center"],[26.434429308807825,-95.9])
        unit = center/np.linalg.norm(center)
        a,b = [unit@v["vector"] for v in q["variants"][:2]]
        y = 6-i
        ax.plot([a,b],[y,y],lw=2,color="#A3B2BC")
        individual = [unit@d["vector"] for d in r["detectors"]]
        ax.scatter(individual,[y+.065]*2,marker="|",s=122,lw=1.15,color=INK,zorder=4)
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
    fig.text(.08,.05,"Ticks show the two original detector fits. The two windows give opposite directions in region 2.",size=9.5,color=GRAY)
    fig.text(.08,.025,"The broader F146 images lacked usable alignment stars. A second passband could not verify the shifts.",size=9.5,color=GRAY)
    fig.savefig(HERE/"orion.png",dpi=145,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    main()
