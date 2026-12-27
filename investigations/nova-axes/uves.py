"""Differential velocities from the ESO UVES extracted spectra."""
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import correlate,correlation_lags
from lines import CVEL
SEG=[(600,608),(608,616),(616,625),(633,641),(641,650),(660,670),(670,680),
 (510,518),(518,526),(526,535),(540,548),(548,556),(556,565),(627.7,630.9)]
def cc(x,y,limit=75):
 c=correlate(x,y,method="fft")
 j=correlation_lags(len(x),len(y))
 c=c[abs(j)<=limit];j=j[abs(j)<=limit]
 i=c.argmax()
 a,b,_=np.polyfit(np.arange(-1,2),c[i-1:i+2],2)if 0<i<len(c)-1 else (-1,0,0)
 return j[i]-b/(2*a),c[i]/np.linalg.norm(x)/np.linalg.norm(y)
def stack(r,air=False):
 # Median co-moving template, keeping the high-S/N seed's velocity zero.
 grid=np.arange(len(r[0]))
 t=np.median(r,axis=0)if air else r[0]
 out=[]
 for _ in range(3):
  m=np.array([cc(x,t,5 if air else 75)for x in r])
  out.append(m)
  z=[np.interp(grid+v,grid,x)for x,(v,c)in zip(r,m)if air or c>.3]
  t=np.median(z,axis=0)
  if not air:t=np.interp(grid+cc(t,r[0])[0],grid,t)
 return np.column_stack([out[-1],out[0][:,0]])
def products():
 from obtain import eso,uves
 from astropy.coordinates import EarthLocation,SkyCoord
 from astropy.time import Time
 from astropy.io import fits
 from astropy.utils import iers
 import hashlib
 iers.conf.auto_download=False
 site=EarthLocation.from_geodetic(-70.4046,-24.6272,2635)
 star=SkyCoord(267.55484,-6.70794,unit='deg')
 rows=list(uves().sort_values('snr',ascending=False).itertuples())
 times=Time([r.t_min+r.t_exptime/172800 for r in rows],format='mjd',scale='utc',location=site)
 vel=star.radial_velocity_correction(obstime=times).to_value('km/s')
 jd=(times.tdb+times.light_travel_time(star)).jd-2400000
 y=[{} for _ in SEG];ledger=[]
 for i,row in enumerate(rows):
  key=row.dp_id
  p=eso(key)
  with fits.open(p)as h:
   a=h[0].header
   assert a['SPECSYS']=='TOPOCENT' and abs(a['MJD-OBS']-row.t_min)<1.e-4
   assert abs(a['RA']-267.55484)<.004 and abs(a['DEC']+6.70794)<.004
   x=h[1].data[0]
   w=x['WAVE']/10
   fl=x['FLUX_REDUCED']
   ok=(fl>0)&np.isfinite(fl)&(x['ERR_REDUCED']>0)
   if 'QUAL_REDUCED'in h[1].columns.names:ok&=x['QUAL_REDUCED']==0
   for j,(l,b)in enumerate(SEG):
    g=l*np.exp(np.arange(int(CVEL*np.log(b/l)))/CVEL)
    u=g if j==len(SEG)-1 else g/(1+vel[i]/CVEL)
    good=np.interp(u,w,ok,left=0,right=0)>.99
    if np.mean(good)<.8:continue
    z=np.interp(u,w[ok],fl[ok])
    med=np.median(z)
    z=np.clip(z,med*.35,med*1.15)
    d=np.clip(z/gaussian_filter1d(z,70)-1,-.45,.07)
    if j==len(SEG)-1:d-=gaussian_filter1d(d,6)
    d[~good]=0
    y[j][i]=d-d.mean()
   ledger.append([key,hashlib.sha256(p.read_bytes()).hexdigest(),jd[i],vel[i],int(row.em_max>7.e-7),row.snr])
 v=np.full((len(rows),len(SEG),3),np.nan)
 for j,data in enumerate(y):
  v[list(data),j]=stack(list(data.values()),j==len(SEG)-1)
 return ledger,v

def nightly(ledger,v,seg=slice(7),seed=False,setup=None,corr=False):
 # Zero points for distinct windows from shared spectra. Use one median per UT-noon night.
 t,_,g=np.array([r[2:5]for r in ledger]).T
 vel=v[:,seg,2 if seed else 0].copy()
 qual=v[:,seg,1]
 vel[qual<.3]=np.nan
 for j in range(1,vel.shape[1]):
  vel[:,j]-=np.nanmedian(vel[:,j]-vel[:,0])
 if corr:vel-=v[:,[-1],0]
 m=np.any(np.isfinite(vel),axis=1)
 if setup is not None:m&=g==setup
 z=np.c_[t[m],np.nanmedian(vel[m],axis=1)]
 nights=np.floor(z[:,0])
 return np.array([np.median(z[nights==i],axis=0) for i in np.unique(nights)])
