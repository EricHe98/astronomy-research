from errors import *
def randoms(t,y,a,dy,ref,draws=2048):
 f,g,U,e,D=spectra(t,y,a,dy)
 near=abs(2/f/ref-1)<.03
 rng=np.random.default_rng(198162)
 # Treat nearby pointings in a six-hour group as correlated for wild flips.
 groups=np.cumsum(np.diff(t,prepend=t[0])>.25)
 def peaks(Y):
  ans=[]
  for i in range(0,Y.shape[1],64):
   p=(U.reshape(-1,len(t))@Y[:,i:i+64]).reshape(len(f),2,-1)
   score=p[:,0]**2+p[:,1]**2
   ans.append(np.vstack([score.max(0),score[near].max(0),f[score.argmax(0)]]))
  return np.hstack(ans)
 k=f[np.argmax(g)]
 full=rng.choice([-1,1],size=(groups.max()+1,draws))[groups]
 v=peaks(e[:,None]*full)
 print('blind P',round(2/k,6),'gain',round(g.max(),1),'local',round(g[near].max(),1),'exceedances',(v[0]>=g.max()).sum(),(v[1]>=g[near].max()).sum(),len(np.unique(groups)))
 for amp in [.05,.15,.30,.45]:
  # Elongated body with a varying viewing phase and weak asymmetry.
  phase=2*np.pi*(t[:,None]/ref+rng.random((1,256)))
  sine=np.cos(2*phase)+.12*np.cos(phase+.4)+.08*np.sin(4*phase)
  noise=e[:,None]*full[:,:256]
  v=peaks(noise+amp*.5*sine/dy[:,None])
  print(amp,'recovered',np.sum(abs(2/v[2]/ref-1)<.01),flush=True)
if __name__=='__main__':
 for m in [0,1]:
  d=stats(13667,m)
  t,y,a,err,merr,sig=d.T[:6]
  randoms(t,y,a,sig,[1.829,.4295][m])
