"""Plot the eight published directions on the initial detector mosaic from cached polygons."""
import json
from pathlib import Path
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.patches import Polygon

HERE=Path(__file__).resolve().parent
summary=json.loads((HERE/"coverage.json").read_text())
cache=HERE.parents[2]/"data/cache/ecliptic/region_20261218.json"
rows=json.loads(cache.read_text())
prefix=summary["inventory"]["position_controls"]["NMSR01"]["dataset"].split("_wfi")[0]+"_wfi"
first=sorted([v for v in rows if v["fileSetName"].startswith(prefix)],key=lambda v:v["fileSetName"])
assert len(first)==18
ra,dec=summary["field_centre_deg"]


def plane(p):
    return (np.array(p)-[ra,dec])*[60*np.cos(np.deg2rad(dec)),60.]


fig,ax=plt.subplots(figsize=(10,5.9))
fig.subplots_adjust(left=.09,right=.94,bottom=.16,top=.84)
fig.text(.09,.921,"All eight reported positions fall on the expected detectors",fontsize=16,weight="bold",color="#162945")
fig.text(.09,.875,"First Roman F146 exposure · 30 September 2026 · Diagram from archive footprints and catalogue coordinates",fontsize=10)
for item in first:
    poly=plane(np.array(item["s_region"].split()[2:],float).reshape(-1,2))
    ax.add_patch(Polygon(poly,closed=True,fc="#e8f2f5",ec="#728fa0",lw=1))
    ax.text(*poly.mean(axis=0),item["detector"][-2:],fontsize=8,ha="center",va="center",color="#688395")
for key,r in summary["objects"].items():
    p=plane([r["ra"],r["dec"]])
    col="#a9441e" if not r["accepted"] else "#075c6a"
    ax.scatter(*p,s=34,c=col,zorder=3)
    ax.annotate(key,p,xytext=(6,-10 if key=="NMSR05" else 5),textcoords="offset points",weight="bold",fontsize=9,color=col,
                bbox=dict(facecolor="white",alpha=.78,edgecolor="none",pad=.8))
ax.autoscale()
ax.set_aspect("equal")
ax.invert_xaxis()
ax.set(xlabel="East of field centre (arcmin)",ylabel="North (arcmin)")
ax.spines[:].set_visible(False)
fig.text(.09,.022,"Orange marks the two failed orbit fits. Blue marks candidates with a passing fit. Neither colour establishes a real object.",fontsize=9)
fig.savefig(HERE/"field.png",dpi=130)
