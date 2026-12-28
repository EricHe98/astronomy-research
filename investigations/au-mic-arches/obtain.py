"""Fetch the common STIS roll sets from MAST. Run from this directory."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests
from astropy.io import fits
import sys,time
C=Path('../../data/cache')
def ids(y,step=3):
 p,visits={2010:('obiw',[35,36,38]),2011:('obiw',[31,32,34]),2017:('odlv',[1,3,5]),2019:('oe3m',[1,2,4]),2020:('oebg',[1,2,4]),2021:('oenf',[1,2,3])}[y]
 return [f'{p}{v:02}0{step}0' for v in visits]
def fetch(i):
 name=i+'_crj.fits'
 out=C/name
 if not out.exists():
  for j in range(3):
   try:
    r=requests.get('https://mast.stsci.edu/api/v0.1/Download/file',params={'uri':'mast:HST/product/'+name},timeout=65)
    r.raise_for_status()
    if not r.content.startswith(b'SIMPLE'): raise ValueError(r.content[:128])
    with fits.HDUList.fromstring(r.content) as hd:
     assert hd[0].header['ROOTNAME'].lower()==i and hd['SCI'].data.size>0
    out.write_bytes(r.content);break
   except Exception as exc:
    print(i,str(exc)[:180],flush=True)
    if j==2: raise
    time.sleep(2+j)
 with fits.open(out) as h:
  a,b=h[0].header,h[1].header
  print(i,h[1].shape,*[a.get(k,b.get(k)) for k in ['APERTURE','PROPAPER','EXPTIME','ORIENTAT','CRPIX1','CRPIX2','POSTARG1','POSTARG2']],flush=True)
if __name__=='__main__':
 C.mkdir(parents=True,exist_ok=True)
 with ThreadPoolExecutor(4) as pool:
  list(pool.map(fetch,[i for y in sys.argv[1:] for i in ids(int(y[:4]),int(y[5:]) if len(y)>4 else 3)]))
