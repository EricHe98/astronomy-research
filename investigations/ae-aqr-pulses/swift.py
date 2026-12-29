from obtain import DATA
from concurrent.futures import ThreadPoolExecutor
import requests,re
SW='https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/'
def sdir(j):
 return f'{SW}'+('2005_08' if j<9 else '2005_09')+f'/00030295{j:03d}/uvot/event/'
from astropy.io import fits
import numpy as np
ids=[1,5,6,9]
def fetch(j):
 name=f'sw00030295{j:03d}uw1w1po_uf.evt.gz'
 p=DATA/name
 if not p.exists():
  r=requests.get(sdir(j)+name,timeout=(14,100));r.raise_for_status()
  assert r.content[:2]==b'\x1f\x8b'
  p.write_bytes(r.content)
 return p
if __name__=='__main__':
 with ThreadPoolExecutor(3) as pool:
  for p in pool.map(fetch,ids):
   with fits.open(p) as h:print(p.name,[(x.name,x.header.get('NAXIS2')) for x in h],flush=True)
def extract_swift():
 from astropy.time import Time
 from astropy.coordinates import get_body_barycentric, SkyCoord
 from astropy import units as u
 from astropy.constants import c
 from astropy.utils.iers import conf
 conf.auto_download=False
 vec=SkyCoord(310.038166,-.870849,unit='deg').cartesian.xyz.value
 out=[];k=-1
 for j in ids:
  with fits.open(fetch(j)) as h:
   a=h[1].header;d=h[1].data
   assert a['FILTER']=='UVW1' and a['TIMESYS']=='TT' and a['TIMEZERO']==0.
   x0=a['TCRPX6']+(310.038166-a['TCRVL6'])/a['TCDLT6'];y0=a['TCRPX7']+(-.870849-a['TCRVL7'])/a['TCDLT7']
   for w in h['WINDOW'].data:
    if w['UTELAPSE']<200:continue
    k+=1
    assert w['UTOSSL']==w['UBLOCL']==w['USTALL']==0
    good=(d['EXPREF']==w['EXPREF']) & (d['QUALITY']==0)
    x,y,tt=[d[key][good].astype(float) for key in ('X','Y','TIME')]
    z=(x-x0)**2+(y-y0)**2<30**2
    dx,dy=np.median(x[z]),np.median(y[z])
    rr=np.hypot(x-dx,y-dy)
    assert np.hypot(dx-x0,dy-y0)<5
    unit=181*a['FRAMTIME']
    edges=w['UTSTART']+np.arange(int(w['UTELAPSE']/unit)+1)*unit
    raw=np.histogram2d(tt+.5*a['FRAMTIME'],rr,bins=(edges,[0,10,20,30,40,50,60,90,130,160]))[0]
    mid=.5*(edges[1:]+edges[:-1])
    jt=Time(a['MJDREFI']+a['MJDREFF']+mid/86400,format='mjd',scale='tt')
    light=(vec@get_body_barycentric("earth",jt.tdb).xyz.to(u.m).value)/c.value
    t=jt.tdb.mjd+light/86400
    # Independent core track in 2 s bins to flag gross pointing drift.
    xs=[]
    for v in [x-dx,y-dy]:
     xs.append(np.histogram(tt[rr<10]+.5*a['FRAMTIME'],bins=edges,weights=v[rr<10])[0]/np.maximum(raw[:,0],1))
    out.append(np.column_stack((t,np.full(len(t),k),raw/(unit*w['UDEADC']),*xs)))
 return np.vstack(out)
def sw_band(d,start=20,end=50,bg=(60,90)):
 radii=[0,10,20,30,40,50,60,90,130,160]
 def summed(lo,hi):
  return d[:,2+radii.index(lo):2+radii.index(hi)].sum(1)
 return summed(start,end)-summed(*bg)*(end**2-start**2)/(bg[1]**2-bg[0]**2)
def correct(rate):
 frame=0.0110322
 x=rate*frame
 return -np.log1p(-.984228*x)/(.984228*frame)*(1+.066*x-.091*x**2+.029*x**3+.031*x**4)
def fit_sw(s,limit=.85,dt=100):
 from pulse import center,harmonics,timing,stats,projection,jack,fit,amp
 t,g=s[:,:2].T; y=s[:,2]; wing=sw_band(s,20,50,(130,160))
 # select by mean raw rate over chunks, avoid clipped core
 b=np.unique(g*10000+np.floor((t-t[0])*86400/dt),return_inverse=True)[1]
 mean=lambda y:np.bincount(b,y)/np.bincount(b)
 my=mean(y);mw=mean(wing)
 ix=(my*.0110322<=limit)&(np.bincount(b)>.65*dt/2)
 k=ix[b]
 c=correct(my[ix])
 der=.02/(correct(my[ix]+.01)-correct(my[ix]-.01))
 bl=np.unique(b[k],return_inverse=True)[1]
 y=y[k]; t=t[k];g=np.unique(g[k],return_inverse=True)[1]
 off=c.mean();x=center(t,bl,harmonics(timing(t)))*der[bl,None];r=center(t,bl,y)
 design=np.c_[x,x*(c[bl]-off)[:,None]]
 S=stats(design,r,g)
 a=fit(S.sum(0))[0];j=fit(S.sum(0)-S)[0]
 print('lim',limit,dt,len(a),len(g),len(S),'rate',np.round(np.percentile(c,[0,50,100]),1),'wing',np.round(np.percentile(mw[ix],[0,50,100]),1), 'corr',np.corrcoef(mw[ix],c)[0,1].round(3))
 v=np.r_[a[:4],a[4:]*100,(a[:4]/off-a[4:])*100]
 w=np.c_[j[:,:4],j[:,4:]*100,(j[:,:4]/off-j[:,4:])*100]
 print('mean, slope %, fixed difference %',v.round(3),'jk',jack(w).round(3))
 return c,mw[ix],S
