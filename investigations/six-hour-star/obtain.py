"""Public TESS data. Keep unprocessed mission files in the ignored cache only."""
from pathlib import Path
import zipfile,io,requests,time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from astropy.io import fits

HERE=Path(__file__).resolve().parent
C=HERE.parents[1]/"data/cache/six-hour-star"
DEV=[1,2,28,67,68]
RES=[94,95,96]
RA,DEC=14.86076618,-72.16497982
SPOC="""2019198215352 14 150
2019226182529 15 151
2019253231442 16 152
2019279210107 17 161
2019306063752 18 162
2019331140908 19 164
2019357164649 20 165
2020049080258 22 174
2020078014623 23 177
2020106103520 24 180
2020133194932 25 182
2020160202036 26 188"""

def download(key,url,params,validate,unzip=False):
 C.mkdir(exist_ok=True,parents=True)
 f=C/key
 if not f.exists():
  for j in range(5):
   try:
    r=requests.get(url,params=params,timeout=(15,100));r.raise_for_status()
    b=r.content
    if unzip:
     with zipfile.ZipFile(io.BytesIO(b)) as z:
      name,=[n for n in z.namelist() if n.lower().endswith('.fits')]
      b=z.read(name)
    validate(b)
    f.write_bytes(b)
    print(key,len(b),flush=True)
    break
   except Exception as exc:
    print(key,str(exc)[:150],flush=True)
    if j==4:raise
    time.sleep(1+j)
 return validate(f.read_bytes())

def spoc(row):
 stamp,s,release=map(int,row.split())
 target=160582982
 name=f"tess{stamp}-s{s:04d}-{target:016d}-{release:04d}-s_lc.fits"
 path=f"s{s:04d}/0000/0001/6058/2982/"+name
 def check(b):
  with fits.open(io.BytesIO(b)) as h:
   assert h[0].header["TICID"]==target and h[0].header["SECTOR"]==s and h[1].header["TIMESYS"]=="TDB"
   d=h[1].data
   t=d["TIME"];f=d["PDCSAP_FLUX"].astype(float)
   g=(d["QUALITY"]==0)&np.isfinite(t+f)&(f>0)
   assert g.sum()>5000
   return np.c_[t[g],(f[g]/np.median(f[g])-1)*1000]
 return download(name,"https://archive.stsci.edu/missions/tess/tid/"+path,{},check)

def benchmark():
 with ThreadPoolExecutor(4) as pool:
  d=np.vstack(list(pool.map(spoc,SPOC.splitlines())))
 assert np.all(np.diff(d[:,0])>0)
 np.save(C/'benchmark.npy',d)
 return d

def cut(s):
 def check(b):
  with fits.open(io.BytesIO(b)) as h:
   d=h[1].data
   assert h[0].header['SECTOR']==s and h[1].header['TIMESYS']=='TDB'
   assert d['FLUX'].shape[1:]==(13,13)
   return len(d)
 return download(f"s{s}.fits","https://mast.stsci.edu/tesscut/api/v0.1/astrocut",dict(ra=RA,dec=DEC,x=13,y=13,units="px",sector=s),check,True)

def fetch(sectors):
 with ThreadPoolExecutor(3) as pool:
  print(list(pool.map(cut,sectors)))

def frame(s):
 from astropy.coordinates import get_body_barycentric,SkyCoord
 from astropy.time import Time
 from astropy.wcs import WCS
 from astropy.constants import c
 import astropy.units as u
 with fits.open(C/f's{s}.fits') as h:
  d=h[1].data; x,y=WCS(h[2].header).world_to_pixel_values(RA,DEC)
  j,i=np.indices((13,13)); r=np.hypot(i-x,j-y)
  t=d["TIME"]-d["TIMECORR"]
  X=d['FLUX'].astype(float)
  m=np.isfinite(t)&(d['QUALITY']==0)&np.isfinite(X).all(axis=(1,2))
  X=X[m];t=t[m]
  mid=np.median(X,axis=0)
  if mid[r<1].max()<50:
   print('No illuminated central pixels',s,len(X),mid[r<1].max())
   return
  # Approximate the spacecraft by the geocentre after undoing the CCD-centre correction.
  jd=Time(2457000.,t,format="jd",scale="tdb")
  vec=SkyCoord(RA*u.deg,DEC*u.deg).cartesian.xyz.value
  delay=(vec@get_body_barycentric("earth",jd).xyz.to_value(u.km))/c.to_value(u.km/u.s)
  t=t+delay/86400
  sky=(r>3)&(mid<np.percentile(mid,40))
  b=np.median(X[:,sky],axis=1)
  X-=b[:,None,None]
  im=np.median(X,axis=0)
  ii=X[:,r<1.05].sum(axis=1)
  if len(ii)==0 or np.median(ii)<=0:raise ValueError(s)
  g=(ii>np.median(ii)*.55)&(ii<np.median(ii)*1.45)
  print(s,len(d),m.sum(),g.sum(),t[g][[0,-1]],round(float(x),2),round(float(y),2),np.round(np.percentile(ii[g],[1,50,99]),2),np.percentile((delay-d['TIMECORR'][m]*86400)[g],[0,100]))
  return t[g],X[g],r,float(x),float(y)
def extract(sectors):
 out=[]
 for s in sectors:
  z=frame(s)
  if z is None:continue
  t,X,r,x,y=z
  flux=np.array([X[:,r<ap].sum(axis=1) for ap in [1.05,1.8,2.5]]).T
  out.append(np.c_[t,t*0+s,flux])
 return np.vstack(out)
