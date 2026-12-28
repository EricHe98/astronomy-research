"""Read visit cubes at the two preselected wavelengths."""
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
import warnings
from obtain import C,get,star
NAMES=['jw01232-o003_t001_nirspec_g140m-f100lp','jw03131-o001_t001_nirspec_g140h-f100lp','jw01232-o002_t001_miri_ch1-short','jw02763-o002_t001_miri_ch1-short','jw07806-o005_t003_nirspec_g140m-f100lp','jw07806-o003_t003_nirspec_g140h-f100lp','jw07806-o001_t001_miri_ch1-short']
def header(name):
 n=name+'_s3d.fits'
 file=C/(n+'.head')
 if not file.exists():file.write_bytes(get(n,0,115199))
 with warnings.catch_warnings():
  warnings.simplefilter('ignore')
  with fits.open(file) as h:
   hd=h[1].header
   assert hd['BITPIX']==-32 and hd['BUNIT']=='MJy/sr' and hd['CUNIT3']=='um'
   w=WCS(hd).celestial
   xy=np.array(w.world_to_pixel(star))
   nz,ny,nx=h[1].shape
   wav=hd['CRVAL3']+(1+np.arange(nz)-hd['CRPIX3'])*hd['CDELT3']
   return w,xy,h[1].fileinfo()['datLoc'],ny,nx,wav
def cube(name):
 w,xy,off,ny,nx,wav=header(name)
 rest=5.3401693 if 'miri' in name else 1.6440
 vel=299792.458*(wav/rest-1)-286.7
 i,j=np.searchsorted(vel,[-8000,8000])
 assert 0<i<j<len(wav)
 f=C/(name+'.slice')
 if not f.exists(): f.write_bytes(get(name+'_s3d.fits',off+4*i*ny*nx,off+4*j*ny*nx-1))
 data=np.memmap(f,mode='r',shape=(j-i,ny,nx),dtype='>f4')
 m=w.pixel_scale_matrix*3600
 m[0]*=-1
 return data.astype(float),vel[i:j],m,xy
if __name__=='__main__':
 import sys
 for name in NAMES[:4] if sys.argv[1]=='early' else NAMES:
  z,v,m,xy=cube(name)
  print(name,z.shape,v[[0,-1]],m.round(4),xy.round(2),np.isfinite(z).mean(),flush=True)

from scipy.ndimage import map_coordinates,gaussian_filter
from scipy.optimize import minimize
from arc import M,epochs
def continuum(z,v,low=4050,high=5000):
 # Avoid the 1.664 and 1.677 micron lines
 with warnings.catch_warnings():
  warnings.simplefilter('ignore')
  left,right=[np.nanmedian(z[(v*s>=low)&(v*s<high)],axis=0) for s in (-1,1)]
 slope=(right-left)/(2*np.mean([low,high]))
 return (left+right)/2,slope
def align(n,z,v,m,xy,data):
 mir='miri' in n
 back,slope=continuum(z,v)
 fast=np.nan_to_num(z[np.abs(v)<500]-back).mean(axis=0)
 # MIRI's slow component is weak so use the continuum ring instead.
 image=back if mir else fast
 ref=epochs(data,444 if mir else 657)[0 if '7806' not in n else -1]
 model=gaussian_filter(ref['scene'],4 if mir else 2.8)
 y,x=np.indices(image.shape)
 u=(m@np.array([x-xy[0],y-xy[1]]).reshape(2,-1)).reshape(2,*x.shape)
 win=np.hypot(*u)
 ok=(win<1.20)&(win>.33)&np.isfinite(image)
 val=image[ok];val=val-val.mean()
 def loss(d):
  sample=map_coordinates(model,76+(u[:,ok]-d[:,None])[::-1]/.02,order=1)
  sample-=sample.mean()
  return 1-val@sample/(np.linalg.norm(val)*np.linalg.norm(sample))
 d=minimize(loss,[0.,0.],method='Powell',bounds=[(-.4,.4)]*2)
 assert d.success
 return d.x,1-d.fun
def aperture(n,m,xy,shape,offset,lo=.68,hi=1.08,step=16,start=1):
 y,x=np.indices(shape)
 ti=(np.arange(step)+.5)/step-.5
 base=np.linalg.solve(M,m)
 a=(base@np.stack((x-xy[0],y-xy[1])).reshape(2,-1)-np.linalg.solve(M,offset)[:,None])
 u,v=a[:,:,None]+(base@np.array(np.meshgrid(ti,ti)).reshape(2,-1))[:,None,:]
 dist=np.hypot(u,v)
 group=np.floor((np.arctan2(v,u)*12/np.pi-start)%24/3)
 return np.array([np.mean((dist>=lo)&(dist<hi)&(group==i),axis=1) for i in range(8)])
def integrate(n,z,v,m,xy,offset,lo=.68,hi=1.08,low=4050,high=5000,step=16,start=1):
 w=aperture(n,m,xy,z.shape[1:],offset,lo,hi,step,start)
 b,s=continuum(z,v,low,high)
 q=(z-b-v[:,None,None]*s).reshape(len(v),-1)
 area=np.isfinite(q)@w.T
 cover=area/w.sum(axis=1)
 spec=np.nan_to_num(q)@w.T/np.maximum(cover,.001)
 # velocity element converted to frequency, channels in 10^-23 W/cm^2
 rest=5.3401693 if 'miri' in n else 1.6440
 nu=1.e9*np.diff(v).mean()/rest/(1+(v+286.7)/299792.458)**2
 flux=spec*nu[:,None]*.1*abs(np.linalg.det(m))/206264.806**2
 return flux,cover
def windows(v):
 return np.array([(v>=1200)&(v<3500),abs(v)<600,(v<=-1200)&(v>-3500)])
def measure(n,data):
 z,v,m,xy=cube(n)
 d,corr=align(n,z,v,m,xy,data)
 print(n[:12],'offset',d.round(3),'match',round(corr,3))
 for low,high in [(.68,1.08),(.40,1.30)]:
  f,cover=integrate(n,z,v,m,xy,d,low,high)
  k=windows(v)
  print(low,'SW red/core/blue',(k@f)[:,6].round(2),'all red',(k@f)[0].round(1),'min cover',np.min(cover[k.any(axis=0),6]).round(3),'peak',round(v[k[0]][np.argmax(gaussian_filter(f[:,6],160/np.diff(v).mean())[k[0]])]))
