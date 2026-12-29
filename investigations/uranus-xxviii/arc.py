from track import *
CAND=[57.4,71.8]
def cutgrid(g,n,speed=896.,L=None,r=56150.,dx=100.,num=42):
 # a unit pixel in x is 100 km in arc length and y is outward
 if L is None:L=CAND[n]
 lat,lon=np.mgrid[-num:num+1,-num:num+1]*dx
 phi=np.deg2rad(L+speed*(g['a']-EPOCH[n]))
 return np.array([sample(None,None,bb,ss,r+lat,p+lon/r,g['fix'],g['m']) for p,bb,ss in zip(phi,g['b'],g['S'])])
def values(k):
 g=getready(k)
 pos=cutgrid(g,k//10)
 def stack(v):
  return np.array([map_coordinates(f,c.transpose(2,0,1)[::-1],order=1) for f,c in zip(v,pos)])
 d=np.load(C/(roots[k]+'.npz'))
 raw=np.where((d['q']&~np.uint32(4))==0,d['s'],np.nan)
 med=np.nanmedian(raw,axis=0)
 r=raw-med
 def gauss(w):return gaussian_filter(w,(0,.9,.9))
 fine=np.nan_to_num(r).clip(-2.,2.)
 q=np.isfinite(raw)
 fine=gauss(fine)/gauss(q.astype('f4')).clip(.5)
 return np.stack([stack(g['G']),stack(fine),stack((d['q']==0).astype('f4'))])
def fit(z,span=22):
 ny,nx=np.array(z.shape)//2
 y,x=np.mgrid[-ny:ny+1,-nx:nx+1]
 use=(abs(x)<=span)&(abs(y)<=span)
 x=x[use];y=y[use];u=z[use]
 def f(p):
  a,b,A,s,t,dc,bx,by=p
  return dc+bx*x+by*y+A*np.exp(-.5*(((x-a)/s)**2+((y-b)/t)**2))-u
 sol=least_squares(f,[0,0,u.max(),8,6,np.median(u),0,0],bounds=([-14,-14,0,3,3,-np.inf,-np.inf,-np.inf],[14,14,np.inf,16,14,np.inf,np.inf,np.inf]))
 if not sol.success:raise RuntimeError(sol.message)
 return sol.x
def extract():
 for k in range(16):
  f=C/f'stack{k}.npz'
  if not f.exists():np.savez_compressed(f,z=values(k))
def loadst(k):return np.load(C/f'stack{k}.npz')['z']
def show():
 extract()
 for n,ran in enumerate([range(10),range(10,16)]):
  v=np.array([loadst(i) for i in ran])
  for j in range(2):
   fits=np.array([fit(z) for z in v[:,j].mean(axis=1)])
   t=np.array([getready(i)['a'].mean() for i in ran])-EPOCH[n]
   print('fit,n,j',n,j,np.round(fit(v[:,j].mean((0,1))),3),np.polyfit(t,fits[:,0]/561.5*180/np.pi,1)+[896,CAND[n]])
   print(np.round(np.c_[t,fits[:,:5],v[:,2,:,42,42].mean(1)],3))
if __name__=='__main__':show()