import sys,os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import pandas as pd, numpy as np
from wise import wise,visits
from concurrent.futures import ThreadPoolExecutor
def score(key,ra,dec,t0,t1):
 # Gaia t = days since 2010-01-01 (MJD 55197.5)
 o=wise(str(key),ra,dec); neo=visits(o['neo'],ra,dec); r=dict(source_id=key)
 tm=o['2mass']; aw=o['allwise']
 if len(tm) and tm._r.iloc[0]<3: r.update(K=tm.Kmag.iloc[0],J=tm.Jmag.iloc[0],H=tm.Hmag.iloc[0],tm_r=tm._r.iloc[0])
 if len(aw) and aw._r.iloc[0]<3:
  a=aw.iloc[0]; r.update(W1_2010=a.W1mag,W2_2010=a.W2mag,W3_2010=a.W3mag,W4_2010=a.W4mag,aw_r=a._r,aw_ccf=str(a.ccf))
 if len(neo)<10: return r
 neo=neo[(neo.qi_fact>=0.5)] if 'qi_fact' in neo else neo
 # visits: clusters separated >60d
 neo=neo.sort_values('mjd'); neo['v']=(neo.mjd.diff()>60).cumsum()
 v=neo.groupby('v').agg(mjd=('mjd','median'),n=('mjd','size'),w1=('w1mpro','median'),w2=('w2mpro','median'),
   e1=('w1sigmpro','median'),e2=('w2sigmpro','median'),s2=('w2mpro','std')).reset_index(drop=True)
 v=v[v.n>=3]; r['nvisit_ir']=len(v)
 if len(v)<5: return r
 dip_mjd=55197.5+t0; r['dip_mjd']=dip_mjd
 # baseline: AllWISE-era + NEOWISE visits ending >3yr before dip, else earliest 4
 early=v[v.mjd<dip_mjd-3*365.25]
 if len(early)<3: early=v.head(4)
 base2,base1=np.median(early.w2),np.median(early.w1)
 r.update(base_w1=base1,base_w2=base2,early_n=len(early),early_std2=float(np.std(early.w2)) if len(early)>1 else np.nan,
   early_range2=float(early.w2.max()-early.w2.min()))
 # event window: 4yr before dip start to 2yr after dip end
 ev=v[(v.mjd>=dip_mjd-4*365.25)&(v.mjd<=55197.5+t1+2*365.25)]
 if len(ev):
  i=ev.w2.idxmin(); r.update(peak_w2=v.loc[i,'w2'],peak_w1=v.loc[i,'w1'],peak_mjd=v.loc[i,'mjd'],
   bright2=float(base2-v.loc[i,'w2']),bright1=float(base1-v.loc[i,'w1']),peak_n=int(v.loc[i,'n']))
  # sustained: second brightest event visit
  s=np.sort(ev.w2); r['bright2_2nd']=float(base2-s[1]) if len(s)>1 else np.nan
 r['late_w2']=float(v.tail(3).w2.median()); r['visits']=v.round(3).to_dict('records')
 return r
if __name__=='__main__':
 import json
 o=pd.read_csv('negative-results/planetary-collision/classified.csv')
 runs=json.load(open('negative-results/planetary-collision/runs.json'))
 m=o[o.source_id.isin([int(k) for k in runs])].copy()
 print('WISE pool',len(m),flush=True)
 def one(r):
  try: return score(int(r.source_id),r.ra,r.dec,r.t0,r.t1)
  except Exception as e: print(r.source_id,type(e).__name__,e,flush=True); return dict(source_id=int(r.source_id))
 with ThreadPoolExecutor(6) as ex:
  rows=[]
  for i,x in enumerate(ex.map(one,m.itertuples()),1):
   rows.append(x)
   if i%25==0: print(i,'/',len(m),flush=True)
 json.dump(rows,open('negative-results/planetary-collision/ir.json','w'),default=float,indent=1)
 d=pd.DataFrame([{k:v for k,v in r.items() if k!='visits'} for r in rows]).merge(m,on='source_id',suffixes=('','_g'))
 d['W1W2_2010']=d.W1_2010-d.W2_2010; d['K_W2']=d.K-d.W2_2010
 d.to_csv('negative-results/planetary-collision/ir.csv',index=False)
 print('visits cached; run ledger.py for the non-overlapping test')
 if False: print(d.sort_values('bright2',ascending=False)[['source_id','ra','dec','depth','span','nruns','ruwe','K','W1_2010','W2_2010','W1W2_2010','K_W2','base_w2','bright2','bright2_2nd','bright1','peak_mjd','dip_mjd','early_range2']].head(40).round(3).to_string())
