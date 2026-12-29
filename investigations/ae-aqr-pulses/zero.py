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
def zero(width=24,correction=0):
 out=[]
 for k,n in enumerate(ROOTS):
  with fits.open(raw(n)) as h:
   x=h[0].data.astype(float)
   p=h[1].data
   assert h[0].header['BUNIT']=='COUNTS' and x.shape[1]==1032
   assert np.all(p['FILLCNT']+p['ERRCNT']==0)
   c=x.mean(0).argmax()
   assert abs(c-316)<=1
   live=10*h[0].header['LIVETIME']*7.8125e-6
   main=x[:,c-width:c+width+1]
   rate=main/(live/2)
   y=(main/(1-correction*rate)).sum(1)
   bg=(x[:,c-58:c-34].sum(1)+x[:,c+35:c+59].sum(1))/48
   out.append((y-bg*(2*width+1))/live)
 return np.concatenate(out)
