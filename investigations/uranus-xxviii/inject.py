from stamps import *
from scipy.ndimage import gaussian_filter1d
AREA=56250.
LOW=891.
HIGH=901.
NTR=36
# First phase is arbitrary. Keep injections 10 deg apart, >20 pixels at 4".
def plant(g,r,rate,t0):
 d=np.load(C/(str(g['root'])+'.npz'))
 a=g['a']
 deg=rate*(a-t0)
 ang=deg[:,None]+np.arange(NTR)*360/NTR+.4
 levels=np.array([0.,.02,.05,.10])
 # Alternate levels at each azimuth, saving all four versions separately
 cube=np.zeros_like(d['s'])
 y,x=np.mgrid[-6:7,-6:7]
 for j,(tt,ph) in enumerate(zip(a,ang)):
  ts=np.linspace(-.5,.5,15)
  hd=np.deg2rad(ph[:,None]+ts[None,:]*rate*204/DAY)
  p=sample(None,None,g['b'][j],g['S'][j],np.array(r),hd,g['fix'],g['m'])
  ixy=np.rint(p[:,7]).astype(int)
  for (ix,iy),points in zip(ixy,p):
   r2=(ix+x[...,None]-points[:,0])**2+(iy+y[...,None]-points[:,1])**2
   kernel=(.8/.78**2*np.exp(-r2/(2*.78**2))+.2/1.8**2*np.exp(-r2/(2*1.8**2)))@(1-4*ts**2)
   cube[j,iy+y,ix+x]+=kernel/kernel.sum()
 raw=np.where((d['q']&~np.uint32(4))==0,d['s'],np.nan)
 def sm(z,sigma):return gaussian_filter(z,(0,sigma,sigma))
 samples=[]
 for f in levels:
  v=raw+cube*(26*f)
  med=np.nanmedian(v,axis=0)
  res=v-med
  noise=(.13**2+.003*np.maximum(0,med))**.5
  value=(res/noise).clip(-4,4)
  ok=np.isfinite(value)
  v=np.nan_to_num(value)
  v=v-sm(v,3)/sm(ok.astype('f4'),3).clip(.1)
  G=sm(v*ok,.85)/sm(ok.astype('f4'),.85).clip(.3)
  vals=scan_one({**g,'G':G},[r],1800)[:,0]
  vals=gaussian_filter1d(vals,2.6,axis=-1,mode='wrap')
  samples.append(rotate(vals,deg))
 return np.array(samples)

def injections(n):
 r0=AREA
 units=range(10) if n==0 else range(10,16)
 # planted, move with the design rate
 vals=np.concatenate([plant(getready(i),r0,896,EPOCH[n]) for i in units],axis=1)
 np.savez_compressed(C/f'inject{n}.npz',cube=vals)
 assess(vals)
def assess(vals):
 ix=np.arange(36)*50+2
 for z in vals:
  full=z.mean(axis=0)
  s=(full-np.median(vals[0].mean(axis=0)))/mad(vals[0].mean(axis=0))
  q=np.logical_and.reduce([s[ix]>=5,z[:len(z)//2,ix].mean(axis=0)>0,z[len(z)//2:,ix].mean(axis=0)>0])
  print(np.round(np.percentile(s[ix],[0,16,50,84,100]),1),q.sum(),len(q),flush=True)
if __name__=='__main__':
 for n in range(2):injections(n)
