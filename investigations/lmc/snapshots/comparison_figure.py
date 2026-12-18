"""Display all three paired tests, including failures, with whole-detector intervals."""
import json
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np

from census import HERE
from field_figure import INK,BLUE,ORANGE
from october_figure import style
from reserve import DATES


def main():
    r=json.loads((HERE/"reserve.json").read_text())
    shapes=json.loads((HERE/"shape_repeat.json").read_text())
    fig=plt.figure(figsize=(12.8,6.65))
    fig.text(.045,.92,"Does the clock help on other dates?",size=20,color=INK,weight="bold")
    fig.text(.045,.854,"Each comparison starts on 18 October. The left panel shows the clock test. The right panel tests a shape warning.",
             size=12,color="#465a6b")
    a=fig.add_axes([.155,.245,.365,.47])
    b=fig.add_axes([.65,.245,.288,.47])
    for ax in [a,b]:
        style(ax)
        ax.grid(False)
        ax.set_ylim(-.52,2.52)
        ax.axvline(0,lw=1.2,color=INK,ls=(0,(3,3)))
        ax.set_yticks([2,1,0],["24 October","9 November","10 November"])
        for y in [.5,1.5]:
            ax.axhline(y,color="#dfe8ee",lw=1)
    a.set_title("Reduction in rms error",loc="left",weight="bold",color=INK,size=13,pad=12)
    b.set_title("Extra risk when marked extended",loc="left",weight="bold",color=INK,size=13,pad=12)
    a.axvline(15,color="#889196",lw=1,ls=(0,(1,3)))
    a.set_xlabel("Improvement over predicting no change (%)",color=INK,size=10.5,labelpad=10)
    b.set_xlabel("Difference in large-error rates (percentage points)",color=INK,size=10.5,labelpad=10)
    for y,date in zip([2,1,0],DATES[1:]):
        for j,(mode,color,mark) in enumerate([("broad",ORANGE,"o"),("locked",BLUE,"s")]):
            v=r[date][mode]
            value=100*v["primary"]["gain"]
            bounds=np.array(v["det18"]["ci"])[:,2]*100
            yy=y+.135-.27*j
            a.hlines(yy,*bounds,color=color,lw=2.4)
            a.scatter(value,yy,s=47,color=color,marker=mark,zorder=5)
            a.text(bounds.max()+1.25,yy,"n="+str(v["primary"]["n"]),va="center",color=color,size=9,bbox=dict(facecolor="white",edgecolor="none",pad=.6))
        u=shapes[date]
        if u["ci"]:
            b.hlines(y,*np.array(u["ci"])*100,color=INK,lw=2.4)
            b.scatter(u["difference"]*100,y,s=51,c=INK,zorder=4)
    a.margins(x=.17)
    b.margins(x=.12)
    fig.text(.047,.111,"●   Optical match",color=ORANGE,size=10.5,weight="bold")
    fig.text(.209,.111,"■   Fixed position",color=BLUE,size=10.5,weight="bold")
    fig.text(.37,.111,"Dotted line    15% gain",color="#435d71",size=10.5)
    fig.text(.645,.111,"Large error    |residual| > 0.30 mag",color=INK,size=10.5)
    fig.text(.047,.046,"Lines show 95% detector-block intervals. The position and shape checks were chosen after inspecting 24 October.",
             color="#435d71",size=10.5)
    fig.savefig(HERE/"comparison.png",dpi=140)
    plt.close(fig)


if __name__=="__main__":
    main()
