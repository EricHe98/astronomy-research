from geometry import *
from scipy.signal import find_peaks
def sine(t,f):
 return np.column_stack([np.cos(t*2*np.pi*f),np.sin(t*2*np.pi*f)])
def spectra(t,y,ang,dy,span=(.3,6),over=12):
 df=1./(over*np.ptp(t))
 f=np.arange(*span,df)
 M=np.array([np.ones(len(t)),ang]).T/dy[:,None]
 Y=y/dy
 D=np.eye(len(y))-M@np.linalg.pinv(M)
 e=D@Y
 X=np.array([np.cos(t[None,:]*f[:,None]*2*np.pi),np.sin(t[None,:]*f[:,None]*2*np.pi)]).transpose(1,0,2)/dy
 U=np.linalg.qr((X@D).transpose(0,2,1))[0].transpose(0,2,1)
 gain=np.sum((U@e)**2,axis=1)
 return f,gain,U,e,D
def listing(t,y,ang,dy,period):
 f,p,U,e,D=spectra(t,y,ang,dy)
 u=find_peaks(p,distance=7)[0];top=u[np.argsort(p[u])[::-1]]
 print('months',len(t),'std.mag',round(np.std(y),3),'const',round(float(e@e),1))
 print('all periods near',np.stack([2/f[top[:6]],p[top[:6]]],axis=1).round(5))
 okay=np.abs(2/f/period-1)<.03
 a=p*okay;j=np.argmax(a)
 print('local best',2/f[j],p[j],'rank',np.sum(p[top]>p[j])+1)
def valid(z,j,strict=False):
 u=z[:,j:j+12]
 ok=((u[:,3].astype(int)&(~16 if not strict else -1))==0)&(np.hypot(*u[:,:2].T)<.85)&(u[:,6]<2.25*u[:,8])&(u[:,7]==0)&(u[:,11]>16)
 return ok
def bins(z,j,col=4,strict=False):
 ok=valid(z,j,strict)
 out=[]
 for g in np.unique(z[:,16]):
  a=z[ok&(z[:,16]==g)]
  if len(a)<2:continue
  m=a[:,j+col]*a[:,18]/a[:,17]*(a[:,1]*a[:,2]/1000)**2
  med=np.median(m)
  err=1.4826*np.median(abs(m-med))*1.253/np.sqrt(len(m))
  out.append([np.mean(a[:,0]),-2.5*np.log10(med),np.mean(a[:,3]),max(.03,1.086*err/med),len(m),g])
 return np.array(out)
