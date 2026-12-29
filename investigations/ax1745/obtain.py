"""Public HEASARC products, staged by cohort. Only rebuilds use the network."""
from pathlib import Path
import requests, re, time,hashlib
from concurrent.futures import ThreadPoolExecutor
import numpy as np,pandas as pd
from astropy.io import fits
ROOT=Path(__file__).resolve().parent
C=ROOT.parents[1]/'data/cache/ax1745'
HOST='https://heasarc.gsfc.nasa.gov/FTP/'
TRAIN=['0743630901','0743630801','0402430301']
def directory(obs):
 if len(obs)==10:return HOST+f'xmm/data/rev0/{obs}/PPS/'
 return HOST+f'chandra/data/byobsid/{obs[-1]}/{int(obs)}/primary/'
def products(obs):
 p=C/(obs+'.html')
 C.mkdir(exist_ok=True,parents=True)
 if not p.exists():
  r=requests.get(directory(obs),timeout=55)
  r.raise_for_status()
  if '<a href=' not in r.text: raise ValueError(obs)
  p.write_bytes(r.content)
 s=p.read_text('utf8')
 pat='P'+obs+r'(?:PN|M1|M2)\w{4}[MP]IEVLI\d+.FTZ' if len(obs)==10 else r'acisf\d+N\d+_evt2.fits.gz'
 return sorted(set(re.findall('href="('+pat+')"',s)))
def fetch(pair):
 obs,name=pair
 p=C/name
 if p.exists():return p
 for i in range(4):
  try:
   url=directory(obs)+name
   part=p.with_suffix(p.suffix+'.part')
   with requests.get(url,timeout=(20,140),stream=True) as r:
    r.raise_for_status()
    with part.open('wb') as f:
     for v in r.iter_content(1024**2):f.write(v)
    if 'Content-Length' in r.headers and not r.headers.get('Content-Encoding'):assert part.stat().st_size==int(r.headers['Content-Length'])
   with fits.open(part) as h:
    e=h['EVENTS']
    assert e.header['NAXIS2']>=0 and int(e.header['OBS_ID'])==int(obs)
   part.replace(p)
   print(name,p.stat().st_size,flush=True)
   return p
  except Exception as e:
   print(obs,name,str(e)[:150],flush=True)
   if i==3:raise
   time.sleep(2+i*2)
def get(ids,channels=('PN',)):
 jobs=[]
 for obs in ids:
  files=products(obs)
  print(obs,len(files),flush=True)
  jobs.extend((obs,n) for n in files if n.startswith('acis') or n[11:13] in channels)
 with ThreadPoolExecutor(3) as pool: return list(pool.map(fetch,jobs))
from clocks import DAY,T0,cycles,pred
import json
from astropy.time import Time
from astropy.coordinates import SkyCoord,get_body_barycentric
from astropy.wcs import WCS
from astropy.utils import iers
iers.conf.auto_download=False
AX=SkyCoord('17h45m35.64s -29d01m33.89s')
def correction(times,ref):
 # Local mission seconds (TT). Geocentre approximation, satellite term <0.6 s.
 t=Time(ref,times/DAY,format='mjd',scale='tt')
 return ((t.tdb.jd1-2400000.5-T0+t.tdb.jd2)*DAY-times
          +get_body_barycentric('earth',t).xyz.T.to_value('au')@AX.cartesian.xyz.value*499.004784)
def position(e):
 w=WCS(naxis=2)
 for q,k in [('ctype','TCTYP'),('cdelt','TCDLT'),('crpix','TCRPX'),('crval','TCRVL')]:
  setattr(w.wcs,q,[e.header[k+str([s.upper() for s in e.columns.names].index(t)+1)] for t in ['X','Y']])
 x,y=w.all_world2pix(AX.ra.deg,AX.dec.deg,1)
 return float(x),float(y),abs(w.wcs.cdelt[0])*3600
def extract(obs,path):
 ch=len(obs)!=10
 with fits.open(path) as h:
  e=h['EVENTS'];b=e.header
  assert b['TIMESYS']=='TT' and b['TIMEUNIT']=='s' and b.get('TIMEZERO',0)==0 and b.get('TIMEREF','LOCAL')=='LOCAL'
  ref=b['MJDREF'] if 'MJDREF' in b else b['MJDREFI']+b['MJDREFF']
  a,z=b['TSTART'],b['TSTOP']
  ts=np.linspace(a-120,z+120,2+int((z-a)/240))
  cor=correction(ts,ref)
  def rel(t):return t+np.interp(t,ts,cor)
  x,y,scale=position(e)
  frame=b['TIMEDEL'] if ch else b['FRMTIME']/1000
  inst='ACIS' if ch else path.name[11:13]
  ccd='ccd_id' if ch else 'CCDNR'
  r=8 if ch else 40
  samples=[]
  for lo in range(0,len(e.data),500000):
   d=e.data[lo:lo+500000]
   dr=(d['x']-x)*scale;dy=(d['y']-y)*scale
   dist=np.hypot(dr,dy)
   keep=dist<=r*2
   if not ch: keep&=(d['FLAG']==0)&(d['PATTERN']<=(4 if inst=='PN' else 12))
   en=d['energy'] if ch else d['PI']
   keep&=(en>=2000)&(en<(8000 if ch else 10000))
   samples.append(np.array([d['time'][keep],dist[keep],en[keep],d[ccd][keep],dr[keep],dy[keep]]))
  t,dist,en,chip,dx,dy=np.concatenate(samples,axis=1)
  core=dist<r/2
  mode=int(np.bincount(chip[core if core.any() else dist<=r].astype(int)).argmax()) if (dist<=r).any() else None
  start,end=rel(a),rel(z)
  row=dict(obsid=obs,inst=inst,file=path.name,utc=b['DATE-OBS'],start=start,end=end,frame=frame,chip=mode,counts=int((dist<=r).sum()),x=x,y=y,
           sha256=hashlib.file_digest(path.open('rb'),'sha256').hexdigest())
  if mode is None:return row,None
  if ch:
   g=next(i for i in h if i.name=='GTI' and i.header.get('CCD_ID')==mode)
  else:g=h[f'STDGTI{mode:02}']
  gt=rel(np.array([g.data['START'],g.data['STOP']]).T)
  start0=int(np.floor(start)); edges=np.arange(start0,int(np.ceil(end))+1)
  live=np.zeros(len(edges)-1)
  for l,u in gt:
   m=max(0,int(l-start0));n=min(len(live),int(u-start0)+1)
   if n>m:live[m:n]+=np.clip(np.minimum(edges[m+1:n+1],u)-np.maximum(edges[m:n],l),0,1)
  assert live.max()<1.0001
  t=rel(t)
  src=(dist<=r)&(chip==mode)
  row.update(dict(left=start0,on=int(src.sum()),core=int(core.sum()),seconds=live.sum(),
              dx=np.median(dx[core]) if core.any() else None,dy=np.median(dy[core]) if core.any() else None))
  bg=(dist>=1.25*r)&(dist<=2*r)
  def hist(k):
   return np.histogram(t[k],edges)[0]
  data=np.array([np.rint(live*1000),hist(src),hist(src&(en>=5000)),hist(src&(dist>=(1.5 if ch else 12))),hist(bg),hist(src&core)])
  assert data.max()<65535 and data.min()>=0
  return row,data.astype('uint16')
def build(pairs,stem):
 rows=[]; arrays={}
 for obs,path in sorted(pairs):
  row,data=extract(obs,path)
  row['key']='f%03d'%len(rows)
  rows.append(row)
  if data is not None:arrays[row['key']]=data
  print(obs,row['inst'],row['utc'],row['chip'],row['counts'],row.get('on'),row.get('seconds'),list(cycles(row['start'],row['end'],650)),flush=True)
 np.savez_compressed(ROOT/(stem+'.npz'),**arrays)
 (ROOT/(stem+'.json')).write_text(json.dumps(rows,indent=1,allow_nan=False)+'\n',encoding='utf8',newline='\n')
def cohort(ids,stem,channels=('PN',)):
 get(ids,channels)
 pairs=[(o,C/n) for o in ids for n in products(o) if n.startswith('acis') or n[11:13] in channels]
 assert all(any(o==k for k,_ in pairs) for o in ids)
 build(pairs,stem)
def roster(local=None):
 from astropy.table import Table
 import io
 rows=[]
 for table in ['xmmmaster','chanmaster','numaster']:
  if local is None:
   q=f"SELECT TOP 4000 * FROM {table} WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',266.416,-29.018,0.15))"
   r=requests.get('https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync',params=dict(LANG='ADQL',REQUEST='doQuery',QUERY=q),timeout=90)
   r.raise_for_status()
   t=Table.read(io.BytesIO(r.content),format='votable')
   t.convert_bytestring_to_unicode()
   d=t.to_pandas()
  else:d=pd.read_csv(Path(local)/('acsize-'+table+'.csv'))
  d=d[(d.ra>250)&(d.public_date>1000)&(d.public_date<=61403)&(d.time>=59945)&(d.time<61404)]
  for x in d.itertuples():
   Ch=table=='chanmaster'
   obs=str(int(x.DataLinkID)).zfill(5 if Ch else 10)
   j='chandra' if Ch else ('discovery' if x.time<60676 else 'later')
   if table=='numaster': j='nustar'
   rows.append(dict(obsid=obs,cohort=j,pointing=x.name.strip(),utc_mjd=round(x.time,6),end_est=round(x.time+x.exposure/DAY if Ch else x.end_time,6),mode=x.detector if Ch else (x.observation_mode if j=='nustar' else x.pn_mode),public=int(x.public_date)))
 return pd.DataFrame(rows).sort_values('utc_mjd')
def ids(stem):
 d=pd.read_csv(ROOT/'roster.csv',dtype={'obsid':str})
 return d.obsid[d.cohort==stem].tolist()
def nuurl(o,c,suffix='gti.fits.gz'):
 return HOST+f'nustar/data/obs/{o[1:3]}/{o[0]}/{o}/event_cl/nu{o}{c}01_{suffix}'
def nufile(t):
 obs,cam,kind=t
 url=nuurl(obs,cam,kind)
 p=C/url.split('/')[-1]
 if p.exists():return p
 for tr in range(4):
  try:
   with requests.get(url,stream=True,timeout=(25,160)) as r:
    if r.status_code==404 and kind.startswith("gti"):return None
    r.raise_for_status()
    f=p.with_suffix('.part')
    with f.open('wb') as fd:
     for x in r.iter_content(1024*1024):fd.write(x)
    with fits.open(f) as h:
     if kind.startswith('gti'):assert h[1].name=='STDGTI' and h[1].header['TELESCOP']=='NuSTAR'
     else:assert int(h[1].header['OBS_ID'])==int(obs)
    f.replace(p)
    if kind.startswith('cl'):print(p.name,p.stat().st_size,flush=True)
    return p
  except Exception as er:
   if tr==3:raise
   time.sleep(tr+1)
def nu_gti():
 ob=pd.read_csv(ROOT/'roster.csv',dtype={'obsid':str})
 jobs=[(o,c,'gti.fits.gz') for o in ob.obsid[ob.cohort=='nustar'] for c in 'AB']
 with ThreadPoolExecutor(4) as ex:return list(ex.map(nufile,jobs))
def sample_gti():
 files=nu_gti()
 rows=[]
 for o,p in zip([o for o in ids('nustar') for _ in range(2)],files):
  if p is None:
   print(o,'missing GTI');continue
  with fits.open(p) as h:
   b=h[1].header
   assert b['MJDREFI']==55197 and not b['TIMEZERO']
   ts=np.array([h[1].data['START'],h[1].data['STOP']]).T
   if not ts.size:continue
   g=ts+correction(ts.ravel(),b['MJDREFI']+b['MJDREFF']).reshape(ts.shape)
   for n in cycles(g.min(),g.max(),650):
    a,l=(g-pred(n)).T
    def live(x,y):return np.maximum(0,np.minimum(l,y)-np.maximum(a,x)).sum()
    rows.append(dict(obsid=o,cam=p.name[13],cycle=n,left=live(-650,0),right=live(0,650),mid=live(-20,20)))
 return pd.DataFrame(rows)
def chosen(d):
 return d[(d.mid>=36)&(d.left>=180)&(d.right>=180)].copy()
def nu_download(d):
 jobs=[(o,c,'cl.evt.gz') for o in sorted(chosen(d).obsid.unique()) for c in 'AB']
 with ThreadPoolExecutor(3) as ex:return list(ex.map(nufile,jobs))
