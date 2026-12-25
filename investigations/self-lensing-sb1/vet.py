"""Retrospective tests on every joint trigger. No clock search or template adjustment in V."""
import json
import sys
import numpy as np
from orbits import P, TIC, digest, GM, C, RSUN, rvfit, timing
from calibrate import plan
from hunt import frozen, lookup, save
from population import params, stellar, polarity, lens
from pulse import scatter

def profile(curves,fit):
 # Bin in units of the fitted width, after removing a local level only.
 # Do not fit the original sloping baseline here. It may include a deep eclipse.
 edges=np.arange(-4.125,4.126,.25)
 rows=[]
 for r in fit["events"]:
  c=curves[r["sector"]];x=(c.t-r["t"])/fit["width"]
  nearby=abs(x)<=4.125
  x,y=x[nearby],c.y[nearby]
  level=np.median(y[abs(x)>.75])
  for j,(a,b) in enumerate(zip(edges,edges[1:])):
   z=y[(x>=a)&(x<b)]-level
   if not len(z):continue
   err=max(r["se"],1.253*c.white/np.sqrt(len(z)),1.253*scatter(z)/np.sqrt(len(z)))
   rows.append([j,r['sector'],np.median(z),err,len(z)])
 rows=np.array(rows);out=[]
 for j in np.unique(rows[:,0]):
  z=rows[rows[:,0]==j];weights=z[:,3]**-2
  y=np.average(z[:,2],weights=weights)
  # Cluster scatter of repeated epochs by sector (same-sector events share calibration).
  g=np.unique(z[:,1]);var=1/weights.sum()
  if len(g)>1:
   residual=weights*(z[:,2]-y)
   var=max(var,len(g)/(len(g)-1)*sum(residual[z[:,1]==s].sum()**2 for s in g)/weights.sum()**2)
  out.append([float(j*.25-4),y,np.sqrt(var),int(z[:,4].sum()),len(g)])
 return out

def alternatives(d,v):
 # Descriptive fits only. Bins share baselines, eclipse location is searched,
 # so neither chi-square differences nor exp(-chi2/2) are calibrated odds.
 a=np.array(d+v)
 x,y,e=a[:,:3].T
 def linear(name,extra,positive=True):
  X=np.column_stack([np.ones(len(x)),x,*extra])
  b=np.linalg.lstsq(X/e[:,None],y/e,rcond=None)[0]
  if positive and b[-1]<0:
   b[:-1]=np.linalg.lstsq(X[:,:-1]/e[:,None],y/e,rcond=None)[0]
   b[-1]=0.
  return dict(name=name,cost=float(np.sum(((X@b-y)/e)**2)),coeff=b.tolist())
 # Integrate the templates across 0.25-width display bins.
 def box(x0,w):
  return np.clip(4*(np.minimum(x+.125,x0+w/2)-np.maximum(x-.125,x0-w/2)),0.,1.)
 fit=[linear("flat",[],False),linear("pulse",[box(0,1)]),linear("smooth",[x**2,x**3,x**4],False)]
 dips=[]
 for center in np.arange(-3,3.01,.125):
  for width in [.25,.5,.75,1.,1.5,2.,2.5,3.]:
   dips.append(dict(linear("dip",[-box(center,width)]),center=center,width=width))
 fit.append(min(dips,key=lambda r:r["cost"]))
 flares=[]
 for center in [-.5,-.25,0,.25]:
  for width in [.25,.5,1.,2.]:
   flare=np.where(x<center,0.,np.exp(-(x-center)/width))
   flares.append(dict(linear("flare",[flare]),center=center,width=width))
 fit.append(min(flares,key=lambda r:r["cost"]))
 return sorted(fit,key=lambda r:r["cost"])

def physical_check(o,model,joint,w):
 # Central chord maximizes duration. Extreme amplification envelope ignores
 # occultation, sets I(0)/<I> = 1.5, and allows a smaller primary.
 high=lens(o,1.5*model["m1"],.65*model["r1"])
 ceiling=3000*high["re"]**2/high["r1"]**2
 # Mass lower estimate at nominal separation, ignoring occultation and dilution.
 min_mass=joint["ppt"]*model["r1"]**2*C**2*RSUN/(12000*GM*model["sep"])
 return dict(model={k:float(v) if np.isfinite(v) else None for k,v in model.items()},
             optimistic_ppt=ceiling,nominal_separation_min_mass=min_mass,
             width_ratio=w/model["duration"],overbright=joint["ppt"]-3*joint["se"]>ceiling)

def audit(o,d,v,tab):
 tic=d["tic"]
 data=lookup(o,tic,"D",d)[0];val=lookup(o,tic,"V",v)[0]
 a,b=d["fit"],v["fit"]
 dp=profile(data,a);vp=profile(val,b)
 tests=alternatives(dp,vp)
 return dict(id=o["id"],tic=tic,period=o["period"],eccentricity=o["e"],mass_function=o["fm"],
  physical=physical_check(o,params(o,tab),v['joint'],a['width']),
  symmetry=polarity(a,b,data,val),D=dp,V=vp,models=tests,
  forecasts=[[r['sector'],r['cycle'],r['t'],timing(o,r['cycle'])] for r in a['events']+b['events']])

def review(groups):
 roster=plan();tab=stellar()
 root=P/"audits";root.mkdir(exist_ok=True)
 sample=[]
 for tic,r in json.loads((P/'benchmark.json').read_text()).items():
  d,v=[dict(id=r["source_id"],tic=int(tic),inputs=r[a+"_inputs"],failed={},fit=r[a]) for a in "DV"]
  v["joint"]=r["joint"];sample.append((d,v))
 for group in groups:
  for f in sorted((P/f"{group}_V").glob("*.json")):
   v=json.loads(f.read_text())
   if not v["joint"]["passed"]:continue
   path=frozen(v["id"],group)
   assert v["forecast_sha"]==digest(path)
   sample.append((json.loads(path.read_text()),v))
 for d,v in sample:
  path=root/f"{d['id']}.json"
  if not path.exists():save(path,audit(roster[str(d["id"])],d,v,tab))
  r=json.loads(path.read_text())
  print(d["tic"],round(v["joint"]["ppt"],3),r["symmetry"]["balanced"],r["physical"]["overbright"],
        [(m["name"],round(m["cost"],1)) for m in r["models"][:2]],flush=True)


def uncertainty(stars,group):
 # Keep the three repeats together. Also group by first discovery sector.
 data=[r for r in stars.values() if r["group"]==group and "simulation" in r]
 y=np.array([[event["results"] for event in r["simulation"]["injected"]]for r in data])[:,:,:5,3].mean(1)
 first=np.array([r["orbit"]["events"][0][0] for r in data])
 est=y.mean(0)
 se=y.std(0,ddof=1)/np.sqrt(len(y))
 sectors=np.unique(first)
 leave=np.array([y[first!=s].mean(0) for s in sectors])
 cluster=leave.std(0)*np.sqrt(len(sectors)-1)
 return np.array([est,np.maximum(se,cluster)])

def plot(z,target,selected=310523375):
 import matplotlib
 matplotlib.use("Agg")
 import matplotlib.pyplot as plt
 from matplotlib.ticker import MaxNLocator
 from matplotlib.lines import Line2D
 from matplotlib.patches import Circle
 blue="#12699B";green="#0D8275";red="#AE422D";ink="#142A40";gray="#536779";gold="#C87B21"
 plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10.2,"axes.labelcolor":ink,
 "axes.titlecolor":ink,"axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#AABDC9",
 "xtick.color":gray,"ytick.color":gray,"text.color":ink,"axes.titleweight":"bold","axes.titlesize":13})
 fig,axes=plt.subplots(2,2,figsize=(13.2,9.0))
 fig.subplots_adjust(left=.09,right=.973,bottom=.12,top=.79,wspace=.225,hspace=.55)
 fig.text(.054,.933,"When a white dwarf passes in front of a star",fontsize=23,weight="bold")
 fig.text(.055,.89,"A lens raises the light above both shoulders. A nearby eclipse can fool a local baseline.",fontsize=12,color=gray)
 diag=fig.add_axes([.796,.895,.18,.095],aspect="equal");diag.set_xlim(-1.2,4.3);diag.set_ylim(-1,1);diag.axis("off")
 diag.add_patch(Circle((-.2,0),.87,fc="#F7C874",ec=gold))
 diag.add_patch(Circle((1.86,0),.105,fc="white",ec=blue,lw=1.6))
 for s in (-1,1):diag.plot([.5,1.86,3.95],[s*.14,s*.38,0],color=blue,lw=1.25)
 diag.scatter(4,0,s=24,c=ink);diag.text(1.88,-.95,"Light bending · schematic",fontsize=8,ha="center",color=gray)
 legend=[Line2D([],[],marker=m,ls="",color=c,label=n,ms=6) for m,c,n in [('o',blue,'Discovery'),('D',green,'Withheld')]]
 legend+=[Line2D([],[],ls=ls,color=c,label=n,lw=2)for ls,c,n in [('-',ink,'Centered pulse'),('--',red,'Eclipse allowed to shift')]]
 fig.legend(handles=legend,ncol=4,frameon=False,loc="center left",bbox_to_anchor=(.045,.855))
 mimic=next(r["audit"]for r in z["stars"].values()if r['D']['tic']==selected)
 for ax,row,title in zip(axes.flat,[z['controls']['272090787'],z['controls']['382044802'],mimic],
 ["A   Known lens  ·  SLB5","B   Known lens  ·  SLB6",f"C   False brightening  ·  TIC {selected}"]):
  ax.set_title(title,loc="left",pad=10)
  for part,c,dx,m in [("D",blue,-.033,'o'),("V",green,.033,'D')]:
   x,y,e,_,_=np.array(row[part]).T
   ax.errorbar(x+dx,y,yerr=e,ls="none",marker=m,color=c,ms=3.7,mew=.5,mec="white",elinewidth=1,alpha=.92,capsize=1.5,zorder=4)
  ax.axvspan(-.5,.5,color="#E9F1F6")
  for name in ("pulse","dip"):
   r=next(m for m in row["models"] if m["name"]==name)
   x=np.linspace(-4,4,500)
   x0=r.get("center",0.);w=r.get("width",1.)
   area=np.clip(4*(np.minimum(x+.125,x0+w/2)-np.maximum(x-.125,x0-w/2)),0,1)
   i,j,k=r["coeff"]
   ax.plot(x,i+j*x+(k if name=="pulse" else -k)*area,ls="-" if name=="pulse" else "--",lw=1.8,c=ink if name=="pulse" else red,zorder=3)
  ax.set_xlim(-4.22,4.22);ax.set_xticks(range(-4,5))
  ax.set_xlabel("Time from forecast center (fitted pulse widths)")
  ax.set_ylabel("Relative light (ppt)")
  ax.yaxis.set_major_locator(MaxNLocator(6));ax.grid(axis="y",color="#DDE6EB",lw=.75)
 ax=axes[1,1];ax.set_title("D   Recovery of injected pulses",loc="left",pad=10)
 for g,c,name,dx in [('dwarf',blue,'Higher gravity',-.013),('other',gold,'Remaining stars',.013)]:
  if not any(r['group']==g and 'simulation'in r for r in z["stars"].values()):continue
  y,e=uncertainty(z["stars"],g)
  ax.errorbar(np.array([.2,.4,.7,1.,1.5])+dx,100*y,100*e,fmt='o-',lw=1.7,color=c,label=name,capsize=3,ms=5)
 ax.set_xticks([.2,.4,.7,1.,1.5]);ax.set_xlabel("Injected height before limb darkening (ppt)")
 ax.set_ylabel("Correct and balanced (%)")
 ax.set_ylim(bottom=-2);ax.grid(axis="y",color="#DDE6EB",lw=.75);ax.legend(frameon=False,loc="upper left",fontsize=9)
 fig.text(.054,.042,"1 ppt = 0.1% of the star’s light. Vertical scales differ. Points shift slightly sideways for legibility. Shading marks the locked pulse window.",color=gray,fontsize=10)
 fig.savefig(target,dpi=170,facecolor="white");plt.close(fig)

if __name__=="__main__":
 if "--plot" in sys.argv:
  import gzip
  from verify import FILE
  plot(json.loads(gzip.decompress(FILE.read_bytes())),FILE.with_name("pulses.png"))
 else:review(sys.argv[1:])
