"""Public metadata and scans. Download to the ignored cache only."""
import gzip,io,zipfile,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests
import pandas as pd
import numpy as np
C=Path('../../data/cache/tertiaries')
C.mkdir(parents=True,exist_ok=True)
ESA="https://gea.esac.esa.int/"
IDS={"BH1":"4373465352415301632","BH2":"5870569352746779008","BH3":"4318465066420528000","CY":"101358960442870528","VP":"5517171678276669696"}
def download(p,url,params,token,timeout=230):
 if not p.exists():
  for i in range(4):
   try:
    r=requests.get(url,params=params,timeout=(24,timeout))
    r.raise_for_status()
    b=r.content
    if not b.startswith(b"PK") and not b.startswith(b"\x1f\x8b") and token not in b[:6000]:raise ValueError(repr(b[:250]))
    p.write_bytes(b)
    break
   except Exception as e:
    print(p.name,i,type(e).__name__,flush=True)
    if i==3:raise
    time.sleep(7)
 return p

def tap(name,sql):
 p=download(C/(name+".csv"),ESA+"tap-server/tap/sync",dict(REQUEST="doQuery",LANG="ADQL",QUERY=sql,FORMAT="csv"),b"source_id")
 return pd.read_csv(p,dtype={"source_id":str})
def meta(name):
 ra,de,R,g1,g2={"VP":(119.56012,-49.24487,30,3.9,5.05),"CY":(36.50580,22.44582,1.25,11.4,12.2)}[name]
 sql=f"""SELECT g.source_id,g.ra,g.dec,g.phot_g_mean_mag,g.bp_rp,f.has_epoch_astrometry,f.has_epoch_photometry
 FROM gaiadr4.gaia_source g JOIN gaiadr4.all_source_flags f ON g.source_id=f.source_id
 WHERE g.phot_g_mean_mag BETWEEN {g1} AND {g2} AND
 1=contains(point('ICRS',g.ra,g.dec),circle('ICRS',{ra},{de},{R}))"""
 d=tap(name+"pool",sql)
 t=d[d.source_id==IDS[name]].iloc[0]
 a=d[(d.source_id!=IDS[name])&d.has_epoch_astrometry].dropna().copy()
 a['metric']=((a.phot_g_mean_mag-t.phot_g_mean_mag)/.35)**2+((a.bp_rp-t.bp_rp)/.5)**2
 a=a.sort_values(["metric","source_id"]).head(16)
 assert len(a)>=12
 return a
def data(ids,kind="EPOCH_ASTROMETRY"):
 code=kind+"_"+ids[0]+"_"+str(len(ids))
 p=download(C/(code+".bin"),ESA+'data-server/data',dict(RETRIEVAL_TYPE=kind,ID=','.join(ids),RELEASE="Gaia DR4",FORMAT="csv",DATA_STRUCTURE="DATAMODEL_GAIA",VALID_DATA="false"),b"source_id")
 b=p.read_bytes()
 if b.startswith(b"PK"):
  with zipfile.ZipFile(io.BytesIO(b)) as z:parts=[z.read(k) for k in z.namelist() if k.endswith(('.csv','.csv.gz'))]
 else:parts=[b]
 d=pd.concat([pd.read_csv(io.BytesIO(gzip.decompress(x) if x.startswith(b"\x1f\x8b") else x),dtype={"source_id":str,"transit_id":str}) for x in parts],ignore_index=True)
 assert set(d.source_id)==set(ids)
 return d
BH=[IDS[k] for k in ("BH1","BH2","BH3")]
TARGET=[IDS[k] for k in ("CY","VP")]
def fetch():
 def pool(k):
  a=meta(k)
  print("pool",k,len(a),flush=True)
  g=data(a.source_id.to_list())
  print("done",k,len(g),flush=True)
 def one(args):
  a=data(*args)
  print(args[1],args[0][0],len(a),flush=True)
 with ThreadPoolExecutor(4) as ex:
  jobs=[ex.submit(one,(a,kind))for a,kind in [(BH,"EPOCH_ASTROMETRY"),(TARGET,"EPOCH_ASTROMETRY"),(TARGET,"EPOCH_PHOTOMETRY")]]
  jobs+=[ex.submit(pool,k)for k in ("CY","VP")]
  for j in jobs:j.result()
def vector(x):
 return np.asarray(str(x).strip('()').split(','),float)
def reduce_scan(g,photo=None):
 assert g.transit_id.is_unique and g.source_id.nunique()==1
 if photo is not None:
  photo=photo[photo.source_id==g.source_id.iloc[0]].set_index("transit_id")
  assert photo.index.is_unique
 a=[]
 for r in g.itertuples():
  accepted=np.array([i.strip()=='true' for i in r.used_by_agis_al.strip("()").split(',')])
  t=(vector(r.obs_time_tcb)+r.obs_time_bary_corr)/86400.e9+55197.5
  pa=vector(r.scan_pos_angle)
  w=vector(r.centroid_pos_al); e=vector(r.centroid_pos_error_al)
  ok=np.isfinite(w+e+pa+t+r.parallax_factor_al)&(e>0)
  ok[0]=False
  if sum(ok)<3:continue
  good=ok&accepted
  keep=good if sum(good)>=3 else ok
  def stats(m):
   y=np.median(w[m])
   err=max(np.median(e[m]),1.4826*np.median(abs(w[m]-y)))
   return [y,1.2533*err/np.sqrt(sum(m))]
  flux=col=0.
  if photo is not None and r.transit_id in photo.index:
   f=photo.loc[r.transit_id]
   if np.isfinite(f.g_flux) and f.g_flux>0:flux=f.g_flux
   if np.isfinite(f.bp_mag+f.rp_mag):col=f.bp_mag-f.rp_mag
  gate=np.median(vector(r.gates)[keep])
  a.append([np.median(t[keep]),np.median(pa[keep]),r.parallax_factor_al,*stats(keep),sum(good),*stats(ok),sum(ok),int(r.blended or r.multipeak),flux,col,gate])
 return np.round(sorted(a),8)

def packets(ids,photo=None):
 d=data(ids)
 return {sid:reduce_scan(b,photo) for sid,b in d.groupby('source_id')}

def priors():
 import hashlib
 p=download(C/'mini_agatha.zip','https://zenodo.org/records/17986248/files/mini_agatha.zip',dict(download=1),b"PK")
 assert hashlib.md5(p.read_bytes()).hexdigest()=="8691dcdf6f2fd7a39425148574b7869b"
 with zipfile.ZipFile(p) as z:
  for name,root in [('CY','CYAri'),('VP','HIP38957')]:
   files=[n for n in z.namelist() if root in n and 'posterior_006.txt' in n]
   assert len(files)==1
   d=pd.read_csv(z.open(files[0]),sep=r'\s+')
   df=pd.read_csv(z.open(f'mini_agatha/data/{root}/{root}_hipgaia.hg123'),sep=r'\s+')
   t=pd.read_csv(z.open(f'mini_agatha/data/{root}/{root}_eb.tim1'),sep=r'\s+').to_numpy()
   x=np.c_[d.Pd1,d.e1,d.omega1,d.Mo1,d.Inc1,d.Omega1,d.K1/1000,df.parallax.iloc[-1]-d.dplx,d.Mstar,d.ti,d.gi,d.hi]
   jj=np.random.default_rng(42025).choice(len(x),1024,replace=False)
   t[:,0]-=2400000
   yield name, np.round(x[jj],9),np.round(t,9)

SECTORS=(18,42,43,58,70,71,85)
def tess(sec):
 import hashlib
 from astropy.io import fits
 s=f"s{sec:04d}"
 t=f"{247003050:016d}"
 path='/'.join(t[i:i+4] for i in range(0,16,4))
 url=f"https://archive.stsci.edu/hlsps/tess-spoc/{s}/target/{path}/hlsp_tess-spoc_tess_phot_{t}-{s}_tess_v1_lc.fits"
 p=download(C/f"{s}.fits",url,{},b"SIMPLE")
 with fits.open(p,memmap=False) as h:
  assert int(h[0].header['TICID'])==int(t) and int(h[0].header['SECTOR'])==sec
  tab=h[1].data
  t=tab['TIME'].astype(float)+57000.
  y=tab['SAP_FLUX'].astype(float)
  z=tab['PDCSAP_FLUX'].astype(float)
  q=tab['QUALITY'].astype(np.int64)
  dt=float(h[1].header['TIMEDEL'])
  assert h[1].header['BJDREFI']==2457000 and .001<dt<.03
  H=hashlib.sha256()
  for arr in [t,y,z,q]:
   a=arr.astype('<f8')
   a[np.isnan(a)]=np.nan
   H.update(a.tobytes())
  ok=(q==0)&np.isfinite(t+y+z)&(y>0)&(z>0)
  return np.c_[t[ok],y[ok],z[ok]],dt,H.hexdigest()
