"""Retrieve the two independent monitor products and check their time conventions."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import io, gzip, hashlib, time, requests
import numpy as np
from astropy.io import fits
HERE=Path(__file__).resolve().parent
C=HERE.parents[1]/"data/cache/fast-orbit"
NS="https://gammaray.nsstc.nasa.gov/gbm/science/pulsars/"
SW="https://swift.gsfc.nasa.gov/results/transients/"
ASM="https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/ASMProducts/definitive_1dwell/lightcurves/"
def get(url):
 C.mkdir(parents=True,exist_ok=True)
 path=C/url.rsplit("/",1)[-1]
 for i in range(4):
  try:
   if path.exists():b=path.read_bytes()
   else:
    r=requests.get(url if i%2==0 else url.replace("nsstc","msfc"),timeout=(12,60))
    r.raise_for_status();b=r.content
   raw=gzip.decompress(b) if b.startswith(b"\x1f\x8b") else b
   assert raw.startswith(b"SIMPLE")
   h=fits.open(io.BytesIO(raw),memmap=False)
   assert h[1].header["NAXIS2"]>0
   if not path.exists():path.write_bytes(b)
   print(path.name,hashlib.sha256(b).hexdigest(),len(h))
   return h
  except Exception as exc:
   if i==3:raise
   print(path.name,str(exc)[:140])
   time.sleep(i+1)

def ns(name,batse=False):
 return NS+("batse_lightcurves/"+name+"_batse_psr_hist" if batse else "lightcurves/"+name)+".fits.gz"
def fetch(urls):
 with ThreadPoolExecutor(4) as p:return list(p.map(get,urls))


from velocity import *
def vela():
 g,h=fetch([ns('velax1'),SW+'VelaX-1.lc.fits'])
 d=g[2].data
 sw=h[1].data
 k=(sw["DATA_FLAG"]==0)&(sw["ERROR"]>0)
 orb=[59114.520845,8.964214,0,113.10451,.08715118,162.33252]
 orb[0]-=orb[1]*(90-orb[-1])/360
 residual=(d['BARYTIME']-d['PSRTIME'])*86400-delay(d["PSRTIME"],*orb)
 assert max(abs(residual))<1.e-5
 v=np.c_[d['PSRTIME'],d['FREQUENCY']*1e6,d['FREQUENCY_ERR']*1.e6,d['TSTOP']-d['TSTART']]
 return np.c_[sw["TIME"][k]+.5,sw["RATE"][k]],v
