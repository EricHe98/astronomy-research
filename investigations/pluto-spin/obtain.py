"""Archive inputs for the Pluto moon test. Nothing fetched at import."""
from pathlib import Path
import numpy as np
import csv,io,requests,time
from astropy.io import fits
from astropy.time import Time
from concurrent.futures import ThreadPoolExecutor
ROOT=Path(__file__).resolve().parent
C=ROOT.parents[1]/'data/cache/pluto'
def list_of(ids):
 with (ROOT/('independent.csv' if set(ids)<={10786,1658} else 'frames.csv')).open() as f:
  return [z for z in csv.DictReader(f) if int(z['proposal']) in ids]
def image(r,kind='flc'):
 root=r['root']
 dest=C/(root+'_'+kind+'.fits')
 if not dest.exists():
  C.mkdir(parents=True,exist_ok=True)
  for i in range(4):
   try:
    u='mast:HST/product/'+dest.name
    resp=requests.get('https://mast.stsci.edu/api/v0.1/Download/file/',params={'uri':u}, timeout=(12,60))
    resp.raise_for_status()
    with fits.open(io.BytesIO(resp.content)) as h:
     hd=h[0].header
     assert hd['ROOTNAME'].lower()==root and hd['FILTER']=='F350LP'
     assert np.isclose(hd['EXPTIME'],float(r['seconds']),atol=.1)
     assert abs(hd['EXPSTART']-float(r['start_mjd']))<.0002
     assert h['SCI'].data.ndim==2
    dest.write_bytes(resp.content);break
   except Exception:
    if i==3:raise
    time.sleep(i+1)
 return dest
def batch(ids):
 targets=list_of(ids)
 fail=[]
 def one(r):
  try:return image(r).stat().st_size
  except Exception as e:return r['root'],str(e)[:200]
 with ThreadPoolExecutor(5) as pool:
  for j,z in enumerate(pool.map(one,targets)):
   if isinstance(z,tuple):fail.append(z)
   if j%30==0:print(j,z,len(fail),flush=True)
 print(len(targets),'files, failures',len(fail),fail[:5],flush=True)
 if fail:raise RuntimeError(fail[:5])
