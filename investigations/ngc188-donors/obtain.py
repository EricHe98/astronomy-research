"""Fetch Gaia and WOCS public observations by sky footprint/catalogue, independent of outcome."""
from pathlib import Path
import gzip,io,zipfile,time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
import astropy.units as u
C=Path('../../data/cache/ngc188')
C.mkdir(exist_ok=True,parents=True)
ESA='https://gea.esac.esa.int/'
VIZ='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
def grab(name,url,params,token):
 p=C/name
 if not p.exists():
  for i in range(4):
   try:
    r=requests.get(url,params=params,timeout=(15,110))
    r.raise_for_status()
    assert token in r.content[:4000],r.text[:240]
    p.write_bytes(r.content)
    break
   except Exception:
    if i==3:raise
    time.sleep(3+i*3)
 return p
def field():
 q="""SELECT g.source_id,g.ra,g.dec,g.phot_g_mean_mag,g.bp_rp,f.has_epoch_astrometry FROM gaiadr4.gaia_source g JOIN gaiadr4.all_source_flags f ON g.source_id=f.source_id WHERE g.phot_g_mean_mag BETWEEN 11.5 AND 16.6 AND 1=contains(point('ICRS',g.ra,g.dec),circle('ICRS',11.8,85.25,0.86))"""
 p=grab('gaia.csv',ESA+'tap-server/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),b'source_id')
 a=pd.read_csv(p,dtype={'source_id':str})
 s=pd.read_csv("roster.csv")
 x=SkyCoord(s.ra.to_list(),s.dec.to_list(),unit=(u.hourangle,u.deg))
 y=SkyCoord(a.ra.to_numpy(),a.dec.to_numpy(),unit='deg')
 j,q,_=x.match_to_catalog_sky(y)
 s['sep']=q.arcsec
 for k in ('source_id','phot_g_mean_mag','bp_rp','has_epoch_astrometry'):s[k]=a.iloc[j][k].to_numpy()
 return s,a
def spectra(k):
 cat={'stars':'171/102/table2','rv':'171/102/table3','new':'171/102/table6','old':'137/3743/orb1','prior':'137/3743/table1'}[k]
 p=grab(k+".tsv",VIZ,{'-source':'J/AJ/'+cat,'-out.max':'unlimited','-out.all':1},b'#Name:')
 lines=[l for l in p.read_text(encoding='utf8').splitlines() if l and not l.startswith('#')]
 return pd.read_csv(io.StringIO('\n'.join(lines)),skiprows=[1,2],sep='\t',dtype=str)
def epoch(ids):
 p=C/f"ast_{ids[0]}.zip"
 if not p.exists():
  params=dict(RETRIEVAL_TYPE="EPOCH_ASTROMETRY",ID=','.join(ids),RELEASE="Gaia DR4",FORMAT="csv",DATA_STRUCTURE="DATAMODEL_GAIA",VALID_DATA="false")
  for trial in range(5):
   try:
    r=requests.get(ESA+'data-server/data',params=params,timeout=(25,150))
    r.raise_for_status()
    assert len(r.content)>300 and not r.content.lstrip().startswith(b'<')
    p.write_bytes(r.content);break
   except Exception:
    if trial==4:raise
    time.sleep(6)
 b=p.read_bytes()
 if b[:2]==b'PK':
  with zipfile.ZipFile(io.BytesIO(b)) as z:parts=[z.read(k) for k in z.namelist() if k.endswith(('.csv','.csv.gz'))]
 else:parts=[b]
 a=pd.concat([pd.read_csv(io.BytesIO(gzip.decompress(data) if data[:2]==b'\x1f\x8b' else data),dtype={'source_id':str,'transit_id':str}) for data in parts],ignore_index=True)
 assert set(a.source_id)==set(ids)
 return a

BENCH=[4348,4970,5350]
def sample():
 s,a=field()
 z=spectra("stars")
 z["wocs"]=pd.to_numeric(z.PKM,errors="coerce")
 z["Class"]=z.Class.str.strip()
 z=z.dropna(subset=['wocs']).copy()
 z.wocs=z.wocs.astype(int)
 assert s.sep.max()<.3 and (abs(s.phot_g_mean_mag-s.V)<.25).all()
 s=s.merge(z[['wocs','Class','GaiaDR3','intErr']],on="wocs",validate="1:1")
 assert (s.source_id==s.GaiaDR3).all() and len(s)==21
 pool=z[(z.Class=="SM")&(~z.wocs.isin(s.wocs))].merge(a,left_on="GaiaDR3",right_on="source_id")
 pool=pool[pool.has_epoch_astrometry].copy()
 # Nearest available SM member without replacement per literature target, two rounds.
 chosen=[]
 for repeat in range(2):
  for r in s.itertuples():
   delta=((pool.phot_g_mean_mag-r.phot_g_mean_mag)/.3)**2+((pool.bp_rp-r.bp_rp)/.5)**2
   i=delta.idxmin()
   chosen.append([int(pool.wocs.loc[i]),pool.source_id.loc[i],pool.phot_g_mean_mag.loc[i],r.wocs])
   pool=pool.drop(i)
 return s,pd.DataFrame(chosen,columns=["wocs","source_id","G","for_wocs"])

def batches():
 s,c=sample()
 return [s[s.wocs.isin(BENCH)].source_id.to_list()]+[x[i:i+8] for x in [s[~s.wocs.isin(BENCH)].source_id.to_list(),c.source_id.to_list()] for i in range(0,len(x),8)]
def fetch_epochs():
 def one(ids):
  g=epoch(ids)
  print(ids[0],len(ids),len(g),flush=True)
 with ThreadPoolExecutor(3) as ex:list(ex.map(one,batches()))
def vector(x):
 return np.array(str(x).strip('()').split(','),float)
def visits(g):
 out=[]
 assert g.ra0.nunique()==g.dec0.nunique()==1
 for z in g.itertuples():
  used=np.array([x.strip()=='true' for x in str(z.used_by_agis_al).strip('()').split(',')])
  y=vector(z.centroid_pos_al)
  er=vector(z.centroid_pos_error_al)
  dt=(vector(z.obs_time_tcb)+z.obs_time_bary_corr)/86400.e9
  pa=vector(z.scan_pos_angle)
  ok=used & np.isfinite(y+er+dt+pa+z.parallax_factor_al) & (er>0)
  ok[0]=False
  if ok.sum()<3:continue
  m=lambda x:np.median(x[ok])
  y0=m(y)
  err=max(m(er),1.4826*m(abs(y-y0)))
  out.append([55197.5+m(dt),m(pa),z.parallax_factor_al,y0,np.hypot(.04,1.253*err/np.sqrt(sum(ok))),sum(ok),int(z.multipeak or z.blended)])
 return np.round(sorted(out),8)
def initial():
 s,c=sample()
 ids=s.wocs.to_numpy()
 df=spectra('rv')
 df["wocs"]=pd.to_numeric(df.PKM,errors="coerce")
 df=df[df.wocs.isin(ids)]
 pars=pd.concat([spectra(k) for k in ["old","new"]])
 pars["wocs"]=pd.to_numeric(pars.PKM,errors="coerce")
 pars=pars[pars.wocs.isin(ids)].set_index("wocs")
 out={}
 for a in s.itertuples():
  lines=df[df.wocs==a.wocs]
  W=lines[lines.Tel=='W']
  row=dict(sid=a.source_id,g=a.phot_g_mean_mag,quality=a.Class,sep=round(a.sep,3),precision=float(a.intErr),ignored=lines[lines.Tel!='W'].Tel.value_counts().to_dict())
  if a.wocs in pars.index:
   row["shape"]=pars.loc[a.wocs,['Per','e','omega','T0']].astype(float).tolist()
   row["vel"]=np.c_[W.HJD.astype(float).to_numpy()-2400000,W.RV1.astype(float)].round(5).tolist()
   row["literature"]=pars.loc[a.wocs,['K','e_K']].astype(float).tolist()
  out[a.wocs]=row
 for r in c.itertuples():
  out[r.wocs]=dict(sid=r.source_id,g=r.G,control=int(r.for_wocs))
 return out
def bundle():
 import json
 out=initial()
 batches0=batches()
 obj={row["sid"]:row for row in out.values()}
 assert len(obj)==63
 for ids in batches0:
  for sid,group in epoch(ids).groupby("source_id"):
   obj[sid]['total']=len(group)
   obj[sid]['al']=visits(group).tolist()
 b=gzip.compress(json.dumps(out,allow_nan=False,separators=(',',':')).encode(),mtime=0)
 (C/'observations.json.gz').write_bytes(b)
 print(len(b))
if __name__=="__main__":
 fetch_epochs()
 bundle()
