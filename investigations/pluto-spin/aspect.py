from errors import *
from scipy.optimize import least_squares
REF=[1.829,.4295]
T0=57217.
def combine(m,col=4,ids=IDS,clean=True):
 d=np.concatenate([stats(i,m,col) for i in ids])
 return d[abs(d[:,15])<.14] if clean else d
def X0(d,seasons=True,deg=2):
 a=d[:,2]
 x=np.column_stack([np.ones_like(a),np.log(a+.06),a])
 if seasons:x=np.column_stack([x[:,:deg+1],(d[:,14,None]==np.unique(d[:,14])[1:])])
 return x
def search(m,d,seasons=True,ind=False):
 t=d[:,0]-T0;y=d[:,1];w=1/np.maximum(.05,d[:,5])
 f=2/REF[m]*np.arange(1/1.03,1/.97,.00004*REF[m]/2)
 x0=X0(d,seasons)
 Q=x0*w[:,None]
 z=np.eye(len(t))-Q@np.linalg.pinv(Q)
 r=z@(y*w)
 score=0.
 for yr in np.unique(d[:,14]) if ind else [None]:
  mask=np.ones(len(t),bool) if yr is None else d[:,14]==yr
  if mask.sum()<6:continue
  g=np.exp(2j*np.pi*f[:,None]*t)*w*mask
  G=np.stack([g.real,g.imag],axis=1)@z
  q=np.linalg.qr(G.transpose(0,2,1))[0].transpose(0,2,1)
  score+=np.sum((q@r)**2,axis=1)
 best=find_peaks(score,distance=5)[0]
 k=best[np.argsort(score[best])[::-1][:5]]
 print('ind' if ind else 'shared',seasons,len(t),np.round(r@r,1),np.round(2/f[k],6),np.round(score[k],1))
if __name__=='__main__':
 for m in [0,1]:
  d=combine(m)
  search(m,d)
  search(m,d,False)
  search(m,d,True,True)
  search(m,d[d[:,14]!=13667])
