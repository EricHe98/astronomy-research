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
