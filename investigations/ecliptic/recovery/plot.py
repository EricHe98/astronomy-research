"""Show conservative radial coverage vs the archive, without plotting a nominal orbit."""
import datetime
import json
from matplotlib import pyplot as plt
from matplotlib import dates as mdates
from verify import HERE, ledger, verify

verify()
rows=ledger("daily_caps.csv")
edge=ledger("archive_edges.csv")
mjd0=datetime.datetime(1858,11,17)
def date(day):
    return mjd0+datetime.timedelta(days=int(day))
maxima={}
for r in rows:
    d=int(r["day_mjd"])
    maxima[d]=max(maxima.get(d,0),float(r["cap_deg"]))
days=sorted(maxima)
fig,ax=plt.subplots(figsize=(11,5.45))
fig.subplots_adjust(left=.084,right=.965,top=.75,bottom=.24)
fig.text(.055,.906,"Did a second telescope look in the right place?",fontsize=19,weight="bold",color="#182e44")
fig.text(.055,.836,"No other footprint reached the possible sky region on its observing date. The original Roman night is marked in black.",fontsize=11)
ax.fill_between([date(d) for d in days],[maxima[d] for d in days],0,step="post",color="#b2dfdf",label="Outer limit of all eight search regions")
ax.plot([date(d) for d in days],[maxima[d] for d in days],drawstyle="steps-post",c="#066f71",lw=1.4)
for agency,color in [("Roman","#d15122"),("JWST","#5255a1")]:
    visited=set()
    for r in edge:
        if r["archive"]!=agency:
            continue
        a,b=int(r["start_day"]),int(r["last_day"])
        radius=float(r["lower_edge_deg"])
        # Overlapping detector-level observations may be indistinguishable at this scale.
        point=(a,b,round(radius,2))
        if point in visited:
            continue
        ax.plot([date(a),date(b+1)],[radius,radius],c=color,lw=1.8,alpha=.8,
                label=agency+" footprint limit" if not visited else None)
        visited.add(point)
ax.axvspan(datetime.datetime(2026,9,30,16,20),datetime.datetime(2026,10,1,6,15),color="#172537")
ax.set_xlim(date(min(days)),date(max(days)+1))
ax.set_ylim(0,max(float(r["lower_edge_deg"]) for r in edge)+1)
ax.set_ylabel("Degrees from field centre",fontsize=11)
ax.xaxis.set_major_locator(mdates.MonthLocator())
ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
ax.spines[["top","right","left"]].set_visible(False)
ax.grid(axis="y",color="#e3e9ef")
ax.set_axisbelow(True)
ax.legend(frameon=False,loc="upper center",ncol=3,bbox_to_anchor=(.5,-.12),fontsize=10)
fig.text(.057,.048,"A bar extends over all dates in an archive row. Its height is a lower bound on distance. Shading includes model allowances and failed orbit examples.",fontsize=9.1)
fig.text(.057,.014,"MAST metadata through 18 December 2026  /  2,160 original detector files  /  No Hubble rows returned  /  No target images opened.",fontsize=9,color="#516478")
fig.savefig(HERE/"coverage.png",dpi=150)
