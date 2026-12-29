from obtain import DATA
import requests,gzip,time,io,concurrent.futures as cf
from astropy.io import fits
def fos(name):
 p=DATA/name
 if p.exists():return p
 for attempt in range(4):
  try:
   u='https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HST/product/'+name if attempt%2==0 else 'https://hst.esac.esa.int/tap-server/data?RETRIEVAL_TYPE=PRODUCT&ARTIFACTID='+name
   r=requests.get(u,timeout=(12,50));r.raise_for_status()
   v=r.content
   if v[:2]==b'\x1f\x8b':v=gzip.decompress(v)
   assert v[:6]==b'SIMPLE',v[:100]
   with fits.open(io.BytesIO(v)) as h:
    assert h[0].header['ROOTNAME'].lower()==name[:9]
   p.write_bytes(v)
   return p
  except Exception as e:
   if attempt==3:raise
   print(name, str(e)[:110], flush=True);time.sleep(1+attempt)
import numpy as np
ROOTS=['y180010'+k+'t' for k in '3456789a']+['y1m4010'+k+'t' for k in '3456789ab']
def retrieve():
 names=[root+'_'+key+'.fits' for root in ROOTS for key in ('c0f','c1f','cqf')]
 def fetch(n):
  p=fos(n)
  print(n,p.stat().st_size,flush=True)
 with cf.ThreadPoolExecutor(4) as p:list(p.map(fetch,names))
if __name__=='__main__':retrieve()

def extract():
 from astropy.time import Time
 from astropy.coordinates import get_body_barycentric, SkyCoord
 from astropy import units as u
 from astropy.constants import c
 from astropy.utils.iers import conf
 conf.auto_download=False
 vec=SkyCoord(310.038166,-.870849,unit='deg').cartesian.xyz.value
 out=[]
 for k,n in enumerate(ROOTS):
  with fits.open(fos(n+'_c1f.fits')) as h:
   a=h[0].header; p=h[1].data; x=h[0].data.astype(float)
   assert a['TARGNAME'].strip()=='AE-AQR' and a['GRNDMODE']=='RAPID-READOUT'
   start=a['EXPSTART']
   dt=(a['LIVETIME']+a['DEADTIME'])*7.8125e-6*10
   assert np.max(np.abs((p['FPKTTIME']-start)*86400-(np.arange(len(p))+1)*dt))<.15
   j=Time(start+(np.arange(len(p))+.5)*dt/86400,format='mjd',scale='utc')
   light=(vec@get_body_barycentric("earth",j.tdb).xyz.to(u.m).value)/c.value
   t=j.tdb.mjd+light/86400
   q=fits.getdata(DATA/(n+'_cqf.fits'));l=fits.getdata(DATA/(n+'_c0f.fits'))
   assert np.allclose(l,l[0])
   w=l[0]; good=(q==0).all(0)&(w>=1250)&(w<=2300)
   line=np.logical_or.reduce([(w>i)&(w<j) for i,j in [(1370,1420),(1520,1570),(1620,1670),(1870,1930)]])
   def band(b):
    mask=good & b
    return 1e14*x[:,mask].sum(1)/mask.sum()
   assert not np.any(p['FILLCNT']+p['ERRCNT'])
   out.append(np.column_stack((t,np.full(len(t),k),band(~line),band(w>0),band(line),band((w<1600)&~line),band((w>=1600)&~line))))
 return np.vstack(out)
