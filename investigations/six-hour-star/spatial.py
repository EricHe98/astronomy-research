from model import *
from obtain import *
def residualize(t,Y,B):
 return Y-B@ls(B,Y)
def getpix(s):
 t,X,r,x,y=frame(s)
 Y=X.reshape(len(t),-1)
 yy=Y[:,r.flatten()<1.05].sum(axis=1)
 m=away(t)
 pieces=[]
 for k in chunks(t,1.2):
  z=k[m[k]]
  if np.ptp(t[k])<.6 or len(z)<20 or np.ptp(t[z])<.6: continue
  z=z.copy()
  Z=np.vander(t[z]-t[z].mean(),4)
  a=np.column_stack([Y[z],wave(t[z],F/2,6)])
  pieces.append(residualize(t[z],a,Z))
 a=np.vstack(pieces)
 b=ls(a[:,-12:],a[:,:-12]);g=b[:,r.flatten()<1.05].sum(axis=1)
 V=(b[1]*g[1]+b[7]*g[7])/np.hypot(g[1],g[7])
 V2=(b[3]*g[3]+b[9]*g[9])/np.hypot(g[3],g[9])
 print('f/2 to 3f amplitudes',np.round(np.hypot(g[:6],g[6:]),3))
 e=[]
 for center in [0,.36]:
  u=(phi(t)-center+.5)%1-.5
  # flux just outside minus minimum
  e.append(np.median(Y[(abs(u)>.066)&(abs(u)<.11)],axis=0)-np.median(Y[abs(u)<.016],axis=0))
 E=np.mean(e,axis=0)
 for p in [E,V,V2]:
  j,i=np.indices((13,13));z=r.ravel()<1.9
  print('max',np.unravel_index(np.argmax(p),(13,13)),'XY rel',np.round([p[z]@(w.ravel()[z]-q)/p[z].sum() for w,q in [(i,x),(j,y)]],3),'vs eclipse',np.round(np.corrcoef(E[z],p[z])[0,1],3),'flux',np.round(p[z].sum(),3))
 print('A/B',np.round(E.reshape(13,13)[5:9,5:9],1),'wave',np.round(V.reshape(13,13)[5:9,5:9],1))
 return E,V,V2
