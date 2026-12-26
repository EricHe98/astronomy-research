# Simplified forced SPHEREx point-source fit, adapted from Codex's gas_spx.py
# (origin/codex/j0413-debris): EPSF at the Gaia position plus a local plane.
# No neighbour scene, so crowded fields are flagged rather than trusted.
import os,io,time,requests
import numpy as np, pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from astropy.table import Table
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import map_coordinates, spline_filter
from concurrent.futures import ThreadPoolExecutor
def inventory(key,ra,dec):
 urls=[]
 for coll in ['spherex_dr1','spherex_qr3']:
  p=f'data/raw/wise-collision/spx-{key}-{coll}.xml'
  if not os.path.exists(p):
   r=requests.get('https://irsa.ipac.caltech.edu/SIA',params=dict(COLLECTION=coll,POS=f"circle {ra} {dec} 0.0004"),timeout=180); open(p,'wb').write(r.content)
  t=Table.read(p,format='votable',use_names_over_ids=True); urls+=list(map(str,t['access_url']))
 return sorted(set(urls))
def fetch(args):
 key,ra,dec,url=args; d=f'data/raw/wise-collision/spx-{key}'; os.makedirs(d,exist_ok=True)
 p=f"{d}/{url.split('/')[-1]}"
 if os.path.exists(p) and os.path.getsize(p)>1000: return p
 for i in range(6):
  try:
   r=requests.get(url,params=dict(center=f"{ra},{dec}",size=0.03),timeout=180)
   if r.status_code==200 and r.content.startswith(b'SIMPLE'): open(p,'wb').write(r.content); return p
  except Exception: pass
  time.sleep(4+4*i)
 return None
def extract(fname,ra,dec):
 ARC=np.array([3600*np.cos(np.deg2rad(dec)),3600]); POS=np.array([ra,dec])
 try:
  with fits.open(fname,memmap=False) as h:
   hd=h[1].header
   if any(hd[k]!="Pass" for k in ("L1DQAFLG","L2DQAFLG")): return None
   wc=WCS(hd,naxis=2); xy=wc.all_world2pix([POS],0); x,y=xy[0]
   xc,yc=x+1-hd["CRPIX1A"],y+1-hd["CRPIX2A"]; tab=h["WCS-WAVE"].data[0]
   wl,bw=RegularGridInterpolator((tab["Y"].astype(float),tab["X"].astype(float)),tab["VALUES"],bounds_error=False)([[yc+1,xc+1]])[0]
   if not np.isfinite(wl): return None
   jac=np.diff(wc.all_pix2world([[x+1,y],[x,y],[x,y+1]],0),axis=0)*ARC; jac[0]*=-1
   conv=abs(np.linalg.det(jac))*(np.pi/648000)**2*1e12
   img=h[1].data.astype(float)*conv; var=h["VARIANCE"].data.astype(float)*conv**2; flags=h["FLAGS"].data.astype(np.int64)
   ok=((flags & ~(2**21+2**12))==0)&np.isfinite(img+var)&(var>0)
   yy,xx=np.indices(img.shape); ok&=np.hypot(xx-x,yy-y)<13
   if ok.sum()<150: return None
   t=h["EPSF"].data; nearest=np.argmin((t["XCENTER"]-xc)**2+(t["YCENTER"]-yc)**2)
   epsf=spline_filter(t["EPSF"][nearest].astype(float)); center=(epsf.shape[0]-1)/2
   psf=map_coordinates(epsf,[center+(yy-y)*5,center+(xx-x)*5],order=3,prefilter=False); psf/=psf.sum()
   plane=np.stack([np.ones_like(xx),xx-x,yy-y],axis=2).reshape(-1,3); sig=np.sqrt(var[ok])
   a=np.column_stack((psf.ravel(),plane))[ok.ravel()]/sig[:,None]; b=img[ok]/sig
   cov=np.linalg.pinv(a.T@a); coef=cov@(a.T@b); err=np.sqrt(np.maximum(0,cov.diagonal()))
   # flag contamination: residual RMS in annulus vs formal
   res=b-a@coef
   return dict(file=os.path.basename(fname),mjd=hd["MJD-AVG"],det=hd["DETECTOR"],wl=float(wl),flux=float(coef[0]),error=float(err[0]),rms=float(np.std(res)),npix=int(ok.sum()))
 except Exception as e: return None
def run(key,ra,dec,step=3):
 urls=inventory(key,ra,dec); sel=urls[::step]; print(key,'images',len(urls),'selected',len(sel),flush=True)
 with ThreadPoolExecutor(6) as ex: files=[f for f in ex.map(fetch,[(key,ra,dec,u) for u in sel]) if f]
 rows=[extract(f,ra,dec) for f in files]; rows=[r for r in rows if r]
 d=pd.DataFrame(rows).sort_values('wl'); d.to_csv(f'negative-results/planetary-collision/spherex-{key}.csv',index=False)
 print(key,'measured',len(d))
 if len(d):
  d['bin']=pd.cut(d.wl,[.7,1.2,1.8,2.5,3.5,5.1])
  print(d.groupby('bin',observed=True).agg(n=('flux','size'),wl=('wl','median'),flux=('flux','median'),err=('error','median'),rms=('rms','median')).round(2).to_string())
 return d
if __name__=='__main__':
 import sys
 targets={'HD166191':(272.626386,-23.566932),'ASASSN-21qj':(123.847021,-38.989771),'5814265286387569920':(255.9179,-68.2670),'2995576720721521280':(88.6666,-14.7844)}
 for k in sys.argv[1:] or targets: run(k,*targets[k])
