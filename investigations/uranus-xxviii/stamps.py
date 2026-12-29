from search import *
PEAKS=np.array([[352.,293.2,266.6],[291.,196.2,201.4]])
EPOCH=np.array([60708.06806214727,60955.26506197444])
def stamp(root,code,pix=8):
 i=roots.index(root)
 n=i//10;g=getready(i)
 d,w,xy,t,a,b,S,wt=load(root)
 j=code-706
 phi=np.deg2rad(PEAKS[n,j]+motion(RB[j])*(a-EPOCH[n]))
 pos=np.stack([sample(d,w,bb,ss,np.array(RB[j]),p,g['fix'],g['m']) for bb,ss,p in zip(b,S,phi)])
 v=np.where((d['q']&~np.uint32(4))==0,d['s'],np.nan)
 r=v-np.nanmedian(v,axis=0)
 arr=[]
 for k,(x,y) in enumerate(pos):
  ix,iy=np.rint([x,y]).astype(int)
  cut=r[k,iy-pix:iy+pix+1,ix-pix:ix+pix+1]
  rr,cc=np.indices(cut.shape)
  h=(rr+iy-pix-y)**2+(cc+ix-pix-x)**2
  mask=(h<5**2)&np.isfinite(cut)
  arr.append([np.nanmax(cut[mask]),np.nansum(cut[mask]),np.nanmedian(v[k,iy-pix:iy+pix+1,ix-pix:ix+pix+1][mask]),mask.sum()])
 return np.array(arr)
