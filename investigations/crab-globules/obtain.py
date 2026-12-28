"""Obtain Hubble science planes with pinned identifiers and range validation."""
import argparse,io,time,warnings,hashlib,re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

C=Path("../../data/cache")
ACS=["hst_9787_10_acs_wfc_f550m_j8q410_drc"]+[f"hst_{program}_{j:02}_acs_wfc_f550m_{root}{j:02}_drc" for program,root in [(13510,"jcgt"),(13772,"jcp3")] for j in range(1,5)]
URL="https://mast.stsci.edu/api/v0.1/Download/file/"

def chunk(name,start,n):
 import requests
 path=C/(name+(".head" if start==0 else f".{start}-{n}.bin"))
 if not path.exists():
  for i in range(4):
   try:
    r=requests.get(URL,params={"uri":"mast:HST/product/"+name+".fits"},headers={"Range":f"bytes={start}-{start+n-1}"},timeout=(18,120))
    r.raise_for_status()
    assert r.status_code==206 and r.headers['Content-Range'].startswith(f'bytes {start}-{start+n-1}/') and len(r.content)==n
    path.write_bytes(r.content);break
   except (AssertionError,requests.RequestException) as e:
    print(name,start,str(e)[:110],flush=True)
    if i==3:raise
    time.sleep(3*2**i)
 assert path.stat().st_size==n
 return path.read_bytes()

def plane(name):
 with warnings.catch_warnings():
  warnings.simplefilter('ignore')
  with fits.open(io.BytesIO(chunk(name,0,288000))) as h:
   hdr=h[0].header; sci=h['SCI']; w=WCS(sci.header)
   y,x=sci.shape;off=sci.fileinfo()['datLoc']
   assert sci.header['BITPIX']==-32 and sci.header.get('BSCALE',1)==1
   epoch=2000+(hdr['EXPSTART']-51544.5)/365.25
 n=x*y*4; step=32000000
 data=b"".join(chunk(name,off+i,min(step,n-i)) for i in range(0,n,step))
 return np.frombuffer(data,dtype='>f4').reshape(y,x).astype(float),w,epoch,hashlib.sha256(data).hexdigest()
def get(name):
 a,w,t,sha=plane(name)
 print(name,round(t,3),a.shape,sha[:12],flush=True)
if __name__=='__main__':
 C.mkdir(exist_ok=True,parents=True)
 with ThreadPoolExecutor(3) as pool:list(pool.map(get,ACS))

import pandas as pd
from scipy.ndimage import map_coordinates
PULSAR="3403818172572314624"
ORIGIN=[83.636125,22.0129722222]
FACTOR=3600*np.array([np.cos(np.deg2rad(ORIGIN[1])),1.])
def globules(text):
 text=text.split("Table A.1. Symbols")[-1]
 
 def coord(x):
  a,b,c=map(float,x.split(':'));return a+b/60+c/3600
 rows=[]
 for row in text.splitlines():
  if re.match(r'^\d+ \d+ ',row):
   t=row.split()
   j=next((i for i in range(6,9) if re.match('[+-]0[.]',t[i])),None)
   assert j is not None,row
   ra=15*coord(t[2]);dec=coord(t[3]);u,v=map(float,t[j:j+2])
   x=3600*(ra-83.636125)*np.cos(np.deg2rad(22.01297222))
   y=3600*(dec-22.01297222)
   rows.append([int(t[0]),int(t[1]),ra,dec,x,y,float(t[4]),u,v,int(t[j+2]),t[j+3] if len(t)>j+3 else '-'])
 return pd.DataFrame(rows,columns=['n','field','ra','dec','x','y','r','pmx','pmy','speed','dust'])
 
def reference(f):
 rows=[a for a in f.read_text().splitlines() if a and not a.startswith("#")]
 a=pd.read_csv(io.StringIO("\n".join([rows[0]]+rows[3:])),sep="\t",dtype={"Source":str},skipinitialspace=True)
 for col in a.columns[1:]:a[col]=pd.to_numeric(a[col],errors='coerce')
 a['x']=3600*(a.RA_ICRS-83.636125)*np.cos(np.deg2rad(22.01297222))
 a['y']=3600*(a.DE_ICRS-22.01297222)
 return a

def stars():
 a=reference(C/'ref3.tsv')
 return a[(a.Gmag<20.4)&(a.RUWE<1.5)&(a.e_pmRA<1.5)&(a.e_pmDE<1.5)].reset_index(drop=True)
def pixels(w,xy):
 # Input is projected east and north in arcsec.
 return w.all_world2pix(np.asarray(xy)/FACTOR+ORIGIN,0)
def photocenter(image,x,y,ns=5):
 i,j=int(round(y)),int(round(x))
 a=image[i-ns:i+ns+1,j-ns:j+ns+1]
 if a.shape!=(2*ns+1,2*ns+1) or not np.isfinite(a).all() or np.mean(a==0)>.1:return None
 yy,xx=np.mgrid[-ns:ns+1,-ns:ns+1]
 sky=np.median(a[np.hypot(xx,yy)>=ns-.5]); noise=1.4826*np.median(abs(a-sky))
 v=a-sky
 ux,uy=np.unravel_index(v.argmax(),v.shape)
 if v.max()<8*noise or max(abs(ux-ns),abs(uy-ns))>=ns-1:return None
 x,y=uy-ns,ux-ns
 for _ in range(8):
  g=np.exp(-((xx-x)**2+(yy-y)**2)/(2*1.7**2))
  f=g*np.maximum(v,0)
  x,y=(f*xx).sum()/f.sum(),(f*yy).sum()/f.sum()
 if v.max()/f.sum()>.60:return None
 return j+x,i+y,v.max(),f.sum()

def terms(p):
 return np.column_stack([np.ones(len(p)),np.asarray(p)/100])
def registration(a,w,t,reference):
 ref=reference.copy()
 p=ref[["x","y"]].to_numpy()+ref[["pmRA","pmDE"]].to_numpy()*(t-2016)/1000
 px=pixels(w,p)
 ok=(px[:,0]>8)&(px[:,0]<a.shape[1]-8)&(px[:,1]>8)&(px[:,1]<a.shape[0]-8)
 ii=[];obs=[]
 for i in np.flatnonzero(ok):
  r=photocenter(a,*px[i])
  if r is not None:ii.append(i);obs.append(r)
 assert len(ii)>=4,(t,len(ii))
 obs=np.array(obs)
 sky=(w.all_pix2world(obs[:,:2],0)-ORIGIN)*FACTOR
 off=sky-p[ii]
 x=terms(p[ii])
 ids=ref.Source.to_numpy()[ii]
 use=ids!=PULSAR
 for _ in range(4):
  keep=use.copy()
  co=np.linalg.lstsq(x[keep],off[keep],rcond=None)[0]
  res=off-x@co
  sig=max(.012,1.4826*np.median(abs(res[keep])))
  use=(np.linalg.norm(res,axis=1)<min(.18,3.5*sig))&(ids!=PULSAR)
  if use.sum()<5:break
 spread=np.sqrt(np.mean(res[keep]**2,axis=0))
 h=np.sum((x[keep]@np.linalg.pinv(x[keep].T@x[keep]))*x[keep],axis=1)
 pred=res[keep]/(1-h[:,None])
 return co,p[ii],res,ids,keep,spread,pred

REF=2014.75
MODEL=1080.
STEP=.05
HALF=48
def sample_stamps(a,w,t,co,ref,xy):
 # Define the common grid in the tangent plane at REF, using a midpoint
 # trial expansion. Recover departures by a local two-dimensional search.
 factor=(t-MODEL)/(REF-MODEL)
 y,x=np.mgrid[-HALF:HALF+1,-HALF:HALF+1]*STEP
 local=np.stack([x,y],axis=-1)
 def coords(v):
  v=v*factor
  return pixels(w,v+terms(v)@co)
 centers=coords(xy)
 dx,dy=coords(xy+[1,0])-centers,coords(xy+[0,1])-centers
 star=ref[['x','y']].to_numpy()+ref[['pmRA','pmDE']].fillna(0).to_numpy()*(t-2016)/1000
 res=[]
 for j,z in enumerate(xy):
  u=centers[j]+x[...,None]*dx[j]+y[...,None]*dy[j]
  v=map_coordinates(a,[u[...,1],u[...,0]],order=1,cval=np.nan)
  for pos,mag in zip(star[np.linalg.norm(star-z*factor,axis=1)<4],ref.Gmag[np.linalg.norm(star-z*factor,axis=1)<4]):
   v[np.linalg.norm(local-(pos/factor-z),axis=2)<(.27+.07*max(0,18-mag))]=np.nan
  res.append(v)
 return np.array(res,dtype=np.float32)

def region(name,xy):
 a,w,t,sha=plane(name)
 ref=stars()
 co,z,e,ids,keep,s,pred=registration(a,w,t,ref)
 pos=np.argwhere(ids==PULSAR).ravel()
 puls=e[pos[0]] if len(pos)>0 else [np.nan,np.nan]
 refall=reference(C/'ref3.tsv')
 tiles=sample_stamps(a,w,t,co,refall,xy)
 return tiles,dict(product=name,epoch=t,nref=int(keep.sum()),scatter_mas=np.sqrt(np.mean(pred**2))*1000,dx=puls[0],dy=puls[1],science_sha256=sha),co,z,e,ids,keep

def catalog():
 d=globules((C/'1610.08449.txt').read_text(encoding='utf8'))
 assert d.n.tolist()==list(range(1,93))
 return d
def xygrid(d):
 x=d[['x','y']].to_numpy()
 return np.vstack([x,x+[6.2,3.8]])
def collect(names):
 d=catalog()
 for name in names:
  f=C/(name+'-stamp.npz')
  if f.exists():continue
  tiles,rec,co,z,e,ids,keep=region(name,xygrid(d))
  print(name,rec['nref'],round(rec['scatter_mas'],2),flush=True)
  np.savez(f,im=tiles,co=co,z=z,err=e,ids=ids.astype(str),keep=keep,**rec)
