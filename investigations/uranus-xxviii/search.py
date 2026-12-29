from rings import *
from scipy.ndimage import gaussian_filter
from scipy.signal import find_peaks
from functools import lru_cache
def motion(rad):
 # nominal equatorial circular motion with leading Uranian oblateness
 return np.sqrt(5793950.61/rad**3*(1+1.5*.00334*(25559./rad)**2))*DAY*180/np.pi
RB=[49751.7,53763.,59166.]
def mad(a,axis=None,keepdims=False):
 return np.nanmedian(abs(a-np.nanmedian(a,axis=axis,keepdims=True)),axis=axis,keepdims=keepdims)*1.4826
def prepare(i):
 root=roots[i]
 d,w,xy,t,a,b,S,wt=load(root)
 fix,h=center(d,w,b,S)
 m=mapping(d,w,b,S)
 raw=np.where((d['q']&~np.uint32(4))==0,d['s'],np.nan)
 med=np.nanmedian(raw,axis=0)
 r=raw-med
 # Remove lines, gradients and anomalous values
 noise=(.13**2+.003*np.maximum(0,med))**.5
 value=(r/noise).clip(-4,4)
 ok=np.isfinite(value)
 def sm(z,sigma):
  return gaussian_filter(z,(0,sigma,sigma))
 r=np.nan_to_num(value)
 local=r-sm(r,3)/sm(ok.astype('f4'),3).clip(.1)
 G=sm(local*ok,.85)/sm(ok.astype('f4'),.85).clip(.3)
 return dict(root=root,xy=xy,t=t,a=a,b=b,S=S,m=m,fix=fix,h=h,G=G)
def getready(i):
 out=C/f'frame{i}.npz'
 if not out.exists():np.savez_compressed(out,**prepare(i))
 return dict(np.load(out))
def scan_one(g,rads,N=1800):
 # evaluate in 0.20-degree bins, spacing 0.4–0.5 detector pixel
 theta=np.arange(N)*2*np.pi/N
 pos=sample(None,None,g['b'].mean(),g['S'].mean(axis=0),np.array(rads)[:,None],theta[None,:],g['fix'],g['m'])
 v=np.stack([map_coordinates(frame,pos.transpose(2,0,1)[::-1],order=1) for frame in g['G']])
 return v
def rotate(v,shift):
 n=len(v)
 return np.array([np.roll(row,-int(np.rint(s*v.shape[-1]/360)),axis=-1) for row,s in zip(v,shift)])
def summary(z):
 mid=len(z)//2
 a=z.mean(axis=0)
 out=[]
 for y in [a,z[:mid].mean(axis=0),z[mid:].mean(axis=0)]:
  out.append((y-np.median(y))/mad(y))
 s,b,c=out
 k=np.argsort(-s)
 k0=np.unravel_index(s.argmax(),s.shape)
 return [k0[0],360*k0[1]/a.shape[1],s[k0],b[k0],c[k0],a[k0]]
def blind(group,rb=RB):
 frames=[getready(i) for i in (range(10) if group==0 else range(10,16))]
 t=np.concatenate([g['a'] for g in frames])
 t0=t.mean()
 dr=np.arange(-4,5)*200.
 grid=(np.array(rb)[:,None]+dr[None,:]).ravel()
 f=np.concatenate([scan_one(g,grid) for g in frames])
 print('t0',t0)
 for j,r in enumerate(rb):
  raw=f[:,j*len(dr):(j+1)*len(dr)]
  n=motion(r)
  smear=gaussian_filter1d(raw,2.6,axis=-1,mode="wrap")
  v=rotate(smear,(t-t0)*n)
  print('r,n',r,round(n,4),'all',np.round(summary(v),3),'halves',np.round(summary(v[:len(t)//2]),2),np.round(summary(v[len(t)//2:]),2))
  p=v[:,4].mean(0)
  peaks=find_peaks(np.tile(p,3),distance=14)[0];peaks=peaks[(peaks>=1800)&(peaks<3600)]-1800
  peaks=peaks[np.argsort(-p[peaks])[:6]]
  print('peaks',peaks/5,np.round((p[peaks]-np.median(p))/mad(p),1))
  print('retro',np.round(summary(rotate(smear,-(t-t0)*n)),2))
if __name__=='__main__':
 for j in range(2):blind(j)
