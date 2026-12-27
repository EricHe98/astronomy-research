import os,time,io,requests
import pandas as pd, numpy as np
os.makedirs('data/raw/wise-collision',exist_ok=True)
def get(url,params,path):
 if os.path.exists(path) and os.path.getsize(path)>50: return open(path,'rb').read()
 for i in range(6):
  try:
   r=requests.get(url,params=params,timeout=180); r.raise_for_status(); open(path,'wb').write(r.content); return r.content
  except Exception: time.sleep(5+5*i)
 return b''
IDS=[4066318531598567424,2003208072978602240,1827886030511426944,5076722404106123264,5814265286387569920,2920462587441265536,2995576720721521280,4037381241114850048]
if __name__=='__main__':
 d=pd.read_csv('negative-results/planetary-collision/ir.csv'); d=d[d.source_id.isin(IDS)]
 for r in d.itertuples():
  print('\n',int(r.source_id),round(r.ra,4),round(r.dec,4),'G',round(r.phot_g_mean_mag,2),'dip',round(r.depth,2),'nruns',r.nruns,'RUWE',r.ruwe)
  raw=get("https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",dict(POS=f"CIRCLE {r.ra} {r.dec} {2/3600}",FORMAT="csv",COLLECTION="ztf_dr24"),f'data/raw/wise-collision/ztf-{int(r.source_id)}.csv')
  try:
   z=pd.read_csv(io.BytesIO(raw)); z=z[z.catflags==0]
   for b,g in z.groupby('filtercode'):
    g=g.sort_values('mjd'); print(' ZTF',b,len(g),'mjd',round(g.mjd.min()),round(g.mjd.max()),'med',round(g.mag.median(),3),'p95-med',round(g.mag.quantile(.95)-g.mag.median(),3),'max-med',round(g.mag.max()-g.mag.median(),3),
      'yearly med',g.groupby(((g.mjd-58000)//365).astype(int)).mag.median().round(3).to_dict())
  except Exception as e: print(' ZTF none',len(raw))
