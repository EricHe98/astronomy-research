"""Plot design tolerances only. No image data enter the diagram or calculations."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Circle
import numpy as np

HERE=Path(__file__).resolve().parent
def read(n):
    with (HERE/(n+".csv")).open(encoding="utf-8") as f:
        return list(csv.DictReader(f))

effects=read("profile_effects")
grid=read("variability_grid")
fig=plt.figure(figsize=(12,5.9))
fig.text(.052,.915,"Could a weak flicker survive the glow of the galaxy?",fontsize=20,color="#142d47",weight="bold")
fig.text(.052,.858,"A hypothetical source at 5% of the known nucleus changes by 10%. Every quantity here is a model input or calculation.",fontsize=11.5)
a,b=fig.subplots(1,2,gridspec_kw=dict(left=.05,right=.948,top=.735,bottom=.233,width_ratios=(1.08,1.3),wspace=.485))
a.set(aspect="equal",xlim=(-.19,.69),ylim=(-.33,.335))
a.axis("off")
a.set_title("Two stellar cores · schematic",loc="left",weight="bold",fontsize=13)
for x,r,c,label in [(0,.41,"#a84917","Northwest"),(.495,.44,"#0d6e79","Southeast")]:
    a.add_patch(Circle((x,0),r*.495/2.46,fc=c,ec=c,alpha=.23))
    a.add_patch(Circle((x,0),r*.495/2.46,fc="none",ec=c,lw=1.3))
    a.add_patch(Circle((x,0),.062,fill=False,ls="--",color=c,lw=1))
    a.text(x,.155,label,ha="center",weight="bold",color=c,fontsize=11)
a.text(0,0,"?",fontsize=17,va="center",ha="center",color="#a84917",weight="bold")
a.plot([.495],[0],"o",color="#0d6e79",ms=8)
a.annotate("",xy=(0,-.157),xytext=(.495,-.157),arrowprops=dict(arrowstyle="<->",color="#142d47"))
a.text(.2475,-.224,"0.495″  ≈  8,000 light years",ha="center",color="#142d47",fontsize=10.3)
a.text(.2475,-.300,"Solid circles show half-light radii.",ha="center",fontsize=9.5)
b.set_title("Residual / assumed northwest change",loc="left",weight="bold",fontsize=13)
b.set_xscale("log")
b.set_xlim(.008,7)
b.set_ylim(-.62,2.62)
b.set_yticks([2,1,0],["Scale +0.5%","Width ±1%","Shift ±0.03 pixel"])
b.set_xticks([.01,.05,.2,1,5],["0.01×","0.05×","0.2×","1×","5×"])
b.axvspan(.008,.2,color="#edf5f1")
b.axvline(.2,color="#458372",ls=":")
b.axvline(1,color="#334761",ls="--")
b.spines[["top","left","right"]].set_visible(False)
b.tick_params(axis="y",length=0)
for band,dy,color,marker in [("F115W",.21,"#156571","o"),("F062",0,"#aa4b1c","s"),("F158",-.21,"#6b4f8a","^")]:
    target=next(float(r["signal_uJy"]) for r in grid if r["location"]=="NW" and r["band"]==band
                and float(r["compact_fraction_of_SE"])==.05 and float(r["relative_change"])==.1)
    for y,(test,sz) in enumerate([("shift_pixel",.03),("relative_width",.01),("relative_scale",.005)]):
        v=[r for r in effects if r["location"]=="NW" and r["band"]==band and r["test"]==test
           and abs(float(r["perturbation"]))==sz]
        z=[abs(float(r["total_uJy"]))/target for r in v]
        reference=max(abs(float(r["total_uJy"]))/target for r in v if float(r["aperture_arcsec"]) in [.165,.062])
        b.plot([min(z),max(z)],[y+dy]*2,color=color,lw=2)
        b.plot(reference,y+dy,marker,color=color,label=band if y==2 else None,ms=7)
fig.legend(loc="center",bbox_to_anchor=(.762,.148),ncol=3,frameon=False,fontsize=10)
fig.text(.052,.080,"Dashed circles mark the Webb aperture. Bars span aperture and sign choices. Symbols show the larger absolute effect at the nominal radius.",fontsize=10)
fig.text(.052,.035,"Green shading marks the five-error budget for a single effect. The dashed line marks a false signal as large as the change. Roman bands use colour proxies.",fontsize=9.5)
fig.savefig(HERE/"feasibility.png",dpi=150)
