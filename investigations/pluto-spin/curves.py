from measure import *
def photo(a,c):
 patch,c0=stamp(a,c,10)
 y,x=np.mgrid[-10:11,-10:11]
 u,v=x-c[0]+c0[0],y-c[1]+c0[1]
 d=np.hypot(u,v)
 b=(d>=4.5)&(d<=8.5)
 X=np.stack([u*0+1,u,v,u**2,u*v,v**2],axis=-1)
 for _ in range(4):
  f=np.linalg.lstsq(X[b],patch[b],rcond=None)[0]
  sky=X@f
  res=patch-sky
  dev=np.median(abs(res[b]))*1.4826+1.
  b&=abs(res)<3.5*dev
 def ap(rad):
  mask=np.clip(rad+.5-d,0,1)
  return np.sum(mask*res)
 return np.r_[ap(1.5),ap(2.6),ap(3.6),ap(4.4),dev]
def redo(i):
 z=np.load(C/f'stats{i}.npy')
 out=[]
 for row,v in zip(list_of([i]),z,strict=True):
  with fits.open(image(row),memmap=False) as h:
   a=h['SCI'].data
   pl,pos,cc,shift=locate(h,v[:17])
   vals=[]
   for m,p in enumerate(pos[1:]):
    j=25+12*m
    vals.append(photo(a,p+v[j:j+2]))
   out.append(vals)
 np.save(C/f'ap{i}.npy',np.array(out))
if __name__=='__main__':
 import sys
 for i in sys.argv[1:]:
  redo(int(i));print(i,flush=True)
