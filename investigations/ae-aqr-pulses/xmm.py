import gzip,requests
from obtain import DATA
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
import numpy as np
XURL='https://heasarc.gsfc.nasa.gov/FTP/xmm/data/rev0/0111180201/'
OM=['006','401','402','403','404']
def download_xmm(key):
 p=DATA/key.split('/')[-1]
 if not p.exists():
  r=requests.get(XURL+key,timeout=45);r.raise_for_status()
  with fits.open(__import__('io').BytesIO(gzip.decompress(r.content))) as h:assert len(h)>=2
  p.write_bytes(r.content)
 return p
def raw(k):return download_xmm('ODF/0351_0111180201_OMS'+k+'01FAE.FIT.gz')
def rate(k):return download_xmm('PPS/P0111180201OMS'+k+'TIMESR1001.FTZ')
def get():
 with ThreadPoolExecutor(4) as c:
  a=list(c.map(raw,OM))
  b=list(c.map(rate,OM[3:]))
 return a+b
