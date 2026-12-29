from uv import fos,ROOTS
from astropy.io import fits
from concurrent.futures import ThreadPoolExecutor
import numpy as np
def raw(n):return fos(n+'_d0f.fits')
if __name__=='__main__':
 with ThreadPoolExecutor(4) as pool:
  for n,p in zip(ROOTS,pool.map(raw,ROOTS)):
   with fits.open(p) as h:
    a=h[0].data; v=a.mean(0);i=v.argmax()
    print(n,a.shape,i,round(v[i],1),round(v[:600].sum()),round(v[600:].sum()),a.max(),flush=True)
    if n==ROOTS[0]:print(v[i-20:i+20],h[0].header.get("BUNIT"),h[0].header.get("APER_ID"),h[1].data.names)
