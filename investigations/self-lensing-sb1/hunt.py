"""Stage 2. Compute discovery templates without access to validation data."""
import json
import sys
import time
import numpy as np
import pandas as pd
from concurrent.futures import ThreadPoolExecutor
from orbits import P,HERE,digest
from calibrate import plan
from light import fetch
from identify import matched
from pulse import Curve,scan,decide

def lookup(o,tic,part):
 curves={};errors={}
 for sec in sorted({s for s,k,a in o['events'] if a==part}):
  try:
   t,y,dt,meta=fetch(tic,sec)
   # A sector containing both partitions is split before the baseline and noise fits.
   events=[(k,a) for s,k,a in o['events'] if s==sec]
   if len(set(a for k,a in events))>1:
    k=np.rint((t-o['tc'])/o['period']).astype(int)
    take=np.isin(k,[n for n,a in events if a==part])
    t,y=t[take],y[take]
   if len(t)>10:curves[sec]=Curve(t,y,dt,meta)
   else:errors[sec]="no valid cadences"
  except (OSError,AssertionError,KeyError,ValueError,StopIteration,TypeError) as err:
   errors[sec]=type(err).__name__+" "+str(err)[:100]
 return curves,errors

def fit(o,tic,sep,part,forecast=None):
 data,fail=lookup(o,tic,part)
 f=scan(o,data,part,forecast) if data else None
 return dict(id=o["id"],tic=tic,sep=sep,inputs=[q.meta for q in data.values()],failed=fail,fit=f)

def run(group,part,nworker=8):
 roster=plan()
 assert (P/"trials.json").exists()
 assert all(x["joint"]["passed"] for x in json.loads((P/"benchmark.json").read_text()).values())
 split=pd.read_csv(HERE/"split.csv")
 pairs=matched()
 ids=split[(split.group==group)&(split.status=="split")].source_id.tolist()
 work=P/f"{group}_{part}"
 work.mkdir(exist_ok=True)
 def one(sid):
  path=work/f"{sid}.json"
  if path.exists() or sid not in pairs:return
  tic,sep=pairs[sid]
  o=roster[str(sid)]
  if part=="D":
   out=fit(o,tic,sep,"D")
  else:
   src=P/f"{group}_D"/f"{sid}.json"
   if not src.exists():return
   d=json.loads(src.read_text())
   if not d["fit"] or d["fit"]["snr"]<4:return
   assert d["tic"]==tic
   out=fit(o,tic,sep,"V",d["fit"])
   out["forecast_sha"]=digest(src)
   out["joint"]=decide(d["fit"],out["fit"])
  raw=json.dumps(out,default=lambda v:v.item(),allow_nan=False)
  tmp=path.with_suffix(".part")
  tmp.write_text(raw);tmp.replace(path)
 todo=[sid for sid in ids if sid in pairs and not (work/f"{sid}.json").exists()]
 todo.sort(key=lambda sid:len(roster[str(sid)]["events"]))
 print(group,part,"eligible",len(ids),"linked",sum(sid in pairs for sid in ids),"new",len(todo),flush=True)
 start=time.monotonic()
 with ThreadPoolExecutor(nworker)as pool:
  for j,_ in enumerate(pool.map(one,todo)):
   if j%250==249: print(j+1,"elapsed",int(time.monotonic()-start),flush=True)

if __name__=="__main__":run(sys.argv[1],sys.argv[2],int(sys.argv[3]) if len(sys.argv)>3 else 8)
