"""Translate real 2015 satellite profiles to independent halo locations."""
from measure import *
def donors():
 # Isolated Hydra cores. The outer annulus subtracts local sky, noise included.
 lib=[]
 for r in list_of([13667])[::6]:
  with fits.open(image(r),memmap=False) as h:
   a=h['SCI'].data
   v=ep[r['root']]
   pl,pos,cc,shift=locate(h,v)
   p=pos[2]
   z=point(a,p)
   if z[6]>13 or np.hypot(*z[:2])>.48:continue
   cen=p+z[:2]
   patch,u=stamp(a,cen,7)
   mask=np.hypot(X-(cen-u)[0],Y-(cen-u)[1])
   core=(patch-np.median(patch[(mask>=5)&(mask<7)]))*np.clip(5.-mask,0.,1.)
   if core.max()>1100 or np.max(core[mask>3])>130:continue
   lib.append((core/core.sum(),cen-u,r['root']))
 return lib
def artificial(a,pl,pos,m,flux,rng,donor):
 core,phase,_=donor
 rows=[]
 # Offset azimuth at the real radial distance. Preserve detector column artifacts.
 for angle in np.arange(15,360,15):
  u=np.deg2rad(angle)
  d=pos[m+1]-pl
  p=pl+np.array([[np.cos(u),-np.sin(u)],[np.sin(u),np.cos(u)]])@d
  if min(np.linalg.norm(pos-p,axis=1))<12 or np.linalg.norm(pos[0]-p)<16:continue
  q,xy=stamp(a,p,7)
  offset=phase+rng.normal(0,.08,2)
  s=phot(q+flux*core,offset)
  raw=phot(q,offset)
  rows.append([angle,s[0]/flux,s[1]/flux,s[2]/s[4],s[3],raw[0]/flux])
 return np.array(rows)
def recover(i):
 global ep
 ep=geometry(13667)
 lib=donors()
 rng=np.random.default_rng(7819+i)
 geo=geometry(i)
 out=[]
 for j,r in enumerate(list_of([i])):
  with fits.open(image(r),memmap=False) as h:
   g=geo[r['root']]
   a=h['SCI'].data
   pl,pos,cc,shift=locate(h,g)
   for m in range(2):
    donor=lib[rng.integers(len(lib))]
    while donor[2]==r['root']:donor=lib[rng.integers(len(lib))]
    flux=(18+5*m)*float(r['seconds'])*(1000/(g[1]*g[2]))**2
    z=artificial(a,pl,pos,m,flux,rng,donor)
    out.extend(np.column_stack([np.full(len(z),j),np.full(len(z),m),z]))
 np.save(C/f'recover{i}.npy',np.array(out))
if __name__=='__main__':
 import sys
 for arg in sys.argv[1:]:
  i=int(arg)
  print('positions and photometry',i,flush=True)
  z=reduce(i)
  print(len(z),'Charon',np.percentile(np.linalg.norm(z[:,23:25],axis=1),[50,90,99]),flush=True)
  recover(i)
  print('implants',i,flush=True)
