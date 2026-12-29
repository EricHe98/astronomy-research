from inject import *
def levels(n,r0=56150.):
 units=range(10) if n==0 else range(10,16)
 frames=[getready(i) for i in units]
 t=np.concatenate([g['a'] for g in frames])
 dr=np.arange(-8,9)*150.
 v=np.concatenate([scan_one(g,r0+dr) for g in frames])
 v=gaussian_filter1d(v,2.6,axis=-1,mode="wrap")
 return v,t,dr
def trymotion(v,t,dr,n,rates):
 ans=[]
 for speed in rates:
  z=rotate(v,(t-EPOCH[n])*speed)
  mu=z.mean(axis=0)
  s=(mu-np.median(mu,axis=1,keepdims=True))/mad(mu,axis=1,keepdims=True)
  j,k=np.unravel_index(s.argmax(),s.shape)
  def sig(a):
   q=a[:,j].mean(axis=0)
   return (q[k]-np.median(q))/mad(q)
  m=len(z)//2
  ans.append([speed,dr[j],k/5.,s[j,k],sig(z[:m]),sig(z[m:]),np.sum(z[:,j,k].reshape(-1,10).mean(1)>0)])
 return np.array(ans)
def trial(n):
 v,t,dr=levels(n)
 np.savez_compressed(C/f'grid{n}.npz',v=v,t=t,dr=dr)
 p=trymotion(v,t,dr,n,np.arange(891,901.1,1.))
 print(n,np.round(p,2))
 q=trymotion(v,t,dr,n,[0,-896,810,920,1000])
 print(np.round(q,2))
 speed=p[p[:,3].argmax(),0]
 z=rotate(v,(t-EPOCH[n])*speed)
 mu=z.mean(axis=0)
 s=(mu-np.median(mu,axis=1,keepdims=True))/mad(mu,axis=1,keepdims=True)
 a=s.max(0)
 x=find_peaks(np.tile(a,3),distance=16)[0]
 x=x[(x>=1800)&(x<3600)]-1800;x=x[np.argsort(-a[x])[:10]]
 print('other peaks',np.round(np.c_[x/5,a[x],dr[s[:,x].argmax(0)]],2))
if __name__=='__main__':
 for n in range(2):trial(n)
