"""What the catalogue screen loses, measured on a random non-screened sample."""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from retrieve import retrieve
from spectra import measure
from hunt import is_lead
HERE=os.path.dirname(os.path.abspath(__file__)); RAW=os.path.join(HERE,'..','..','data','raw')
df=pd.read_csv(os.path.join(RAW,'desi','nonscreened.csv'))
os.environ['RETRIEVE_PATHS']='1'
paths=retrieve(df,'nonscreened')
by={(int(r.targetid),r.survey):r for r in df.itertuples()}; rows=[]
for p in paths:
 d=np.load(p,allow_pickle=True)
 for i in range(len(d['targetid'])):
  r=by.get((int(d['targetid'][i]),str(d['survey'][i])))
  if r is not None: rows.append({**r._asdict(),**measure(d['wavelength'],d['flux'][i],d['ivar'][i],r.z,d['mask'][i])})
 d.close()
o=pd.DataFrame(rows); o['lead']=is_lead(o); o.to_csv(os.path.join(HERE,'nonscreened-measured.csv'),index=False)
print(len(o),int(o.lead.sum()),o.score.max()); print(o.nlargest(20,'score')[['targetid','z','score','heii_snr','halpha_snr','oiii_snr','blue_ratio']].to_string())
