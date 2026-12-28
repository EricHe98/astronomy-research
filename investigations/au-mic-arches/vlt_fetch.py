"""Public ESO raw archive. Keep large detector data under the ignored cache."""
from obtain import *
import pandas as pd
import io
def roster():
 m=C/'eso.csv'
 if not m.exists():
  q="""select top 3000 dp_id,object,date_obs,dp_type,dp_cat,filter_path,prog_id,exposure from dbo.raw where instrument='SPHERE' and ra between 311.25 and 311.33 and dec between -31.38 and -31.30 and dp_cat='SCIENCE'"""
  res=requests.get('https://archive.eso.org/tap_obs/sync',params={'REQUEST':'doQuery','LANG':'ADQL','QUERY':q,'FORMAT':'csv'},timeout=70)
  res.raise_for_status()
  m.write_bytes(res.content)
 d=pd.read_csv(m).sort_values('date_obs')
 d=d[(d.filter_path=='B_H')&d.date_obs.str[:10].isin(['2017-10-06','2017-10-07','2018-07-03','2019-09-07','2021-09-03','2021-09-11','2023-08-06','2024-06-12'])]
 return d
def name(i):
 return C/(i.replace(':','_')+'.fits.Z')
def rawget(i):
 path=name(i)
 if path.exists():return
 for j in range(3):
  try:
   now=time.time()
   with requests.get('https://dataportal.eso.org/dataPortal/file/'+i,stream=True,timeout=100) as a:
    a.raise_for_status()
    temp=path.with_suffix('.part')
    with temp.open('wb') as f:
     for block in a.iter_content(2**18): f.write(block)
    size=temp.stat().st_size
    assert size==int(a.headers.get('content-length',size)) and size>200000
    with temp.open('rb') as f:assert f.read(2) in [b'\x1f\x9d',b'SI',b'\x1f\x8b']
    temp.replace(path)
    print(i,size,round(time.time()-now,1),flush=True)
    return
  except Exception as e:
   print(i,str(e)[:120],flush=True)
   if j==2:raise
   time.sleep(5)
def first(i):
 path=name(i).with_suffix('.prefix')
 if path.exists() or name(i).exists():return
 p=name(i).with_suffix('.part')
 if p.exists() and p.stat().st_size>=9400000:
  with p.open('rb') as f:path.write_bytes(f.read(9400000))
  return
 for j in range(3):
  try:
   with requests.get('https://dataportal.eso.org/dataPortal/file/'+i,headers={'Range':'bytes=0-9399999'},timeout=75,stream=True) as a:
    a.raise_for_status()
    if a.status_code!=206 or not a.headers.get('content-range','').startswith('bytes 0-'): raise ValueError('Range unsupported')
    data=a.content
    assert len(data)==min(9400000,int(a.headers['content-range'].split('/')[-1])) and data[:2]==b'\x1f\x9d'
    path.write_bytes(data);print('prefix',i,flush=True);return
  except Exception as e:
   print(str(e)[:100],flush=True)
   if j==2:raise
   time.sleep(30*(j+1))
def order(y):
 d=roster();d=d[d.date_obs.str.startswith({2021:'2021-09-11',20210903:'2021-09-03'}.get(y,str(y))) & (d.dp_type=='OBJECT')]
 return d.dp_id.tolist()
