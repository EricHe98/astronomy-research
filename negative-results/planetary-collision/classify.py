import os
import pandas as pd, numpy as np
def features(g):
 g=g.dropna(subset=['g_mag']).sort_values('g_obs_time')
 if len(g)<30: return None
 # visit = 2-day bins (Gaia FoV pairs ~1.75h, revisits days)
 g=g.assign(day=(g.g_obs_time//2).astype(int))
 v=g.groupby('day').agg(t=('g_obs_time','median'),m=('g_mag','median'),
   bp=('bp_mag','median'),rp=('rp_mag','median'),n=('g_mag','size'),mbright=('g_mag','min')).reset_index(drop=True)
 med=np.median(v.m); mad=np.median(np.abs(v.m-med))
 # baseline from brightest 60% to avoid long dip pulling median
 base=np.median(np.sort(v.m)[:max(5,int(.6*len(v)))])
 bright=np.sort(v.m)[:max(5,int(.6*len(v)))]; scat=np.median(np.abs(bright-np.median(bright)))
 thr=max(.09,6*1.4826*scat) if scat>0 else .09
 faint=(v.m>=base+thr)&(v.mbright>=base+.05)
 # longest run of faint visits allowing no normal visit inside
 best=dict(span=0,nfaint=0,depth=0,t0=np.nan,t1=np.nan)
 i=0
 idx=np.where(faint)[0]
 # runs in visit index
 runs=[]
 for j in idx:
  if runs and j==runs[-1][-1]+1: runs[-1].append(j)
  else: runs.append([j])
 for r in runs:
  span=v.t[r[-1]]-v.t[r[0]]
  if (len(r),span)>(best['nfaint'],best['span']) or (len(r)==best['nfaint'] and span>best['span']):
   best=dict(span=float(span),nfaint=len(r),depth=float(np.max(v.m[r])-base),t0=float(v.t[r[0]]),t1=float(v.t[r[-1]]),
     meandepth=float(np.mean(v.m[r])-base))
 # second distinct faint run depth (repeat eclipses/dips)
 run_depths=sorted([float(np.max(v.m[r])-base) for r in runs],reverse=True)
 # colour in dip vs out
 cold=np.nan
 if best['nfaint']:
  ind=(v.t>=best['t0'])&(v.t<=best['t1']); c=v.bp-v.rp
  if np.isfinite(c[ind]).sum()>=1 and np.isfinite(c[~ind]).sum()>=5: cold=float(np.nanmedian(c[ind])-np.nanmedian(c[~ind]))
 qual=[dict(t0=float(v.t[r[0]]),t1=float(v.t[r[-1]]),span=float(v.t[r[-1]]-v.t[r[0]]),nfaint=len(r),depth=float(np.max(v.m[r])-base)) for r in runs if len(r)>=2 and v.t[r[-1]]-v.t[r[0]]>=30 and np.max(v.m[r])-base>=.15]
 return dict(qual=qual,nvisit=len(v),base=float(base),med=float(med),mad=float(mad),thr=float(thr),
  nruns=len(runs),deep2=run_depths[1] if len(run_depths)>1 else 0.0,
  frac_faint=float(faint.mean()),colour_dip=cold,**best)
if __name__=='__main__':
 b=pd.read_csv('data/raw/gaia-benchmarks.csv')
 for sid,g in b.groupby('source_id'): print(sid,features(g))
 d=pd.read_csv('negative-results/planetary-collision/targets.csv'); rows=[]
 for sid in d.source_id:
  p=f'data/raw/gaia-epoch/{sid}.csv'
  if not os.path.exists(p): continue
  try: f=features(pd.read_csv(p))
  except Exception: f=None
  if f: rows.append(dict(source_id=sid,**f))
 o=pd.DataFrame(rows).merge(d,on='source_id'); import json; json.dump({str(int(r.source_id)):r.qual for r in o.itertuples() if r.qual},open('negative-results/planetary-collision/runs.json','w'))
 o=o.drop(columns=['qual']); print('classified',len(o),'/',len(d))
 o.to_csv('negative-results/planetary-collision/classified.csv',index=False)
 # long sustained: >=3 faint visits spanning >=40d, depth>=.15
 m=o[(o.nfaint>=3)&(o.span>=40)&(o.depth>=.15)]
 print('long',len(m)); print(m.sort_values('depth',ascending=False)[['source_id','ra','dec','phot_g_mean_mag','bp_rp','MG','ruwe','nvisit','nruns','nfaint','span','depth','meandepth','t0','t1','deep2','colour_dip']].head(40).round(3).to_string())
