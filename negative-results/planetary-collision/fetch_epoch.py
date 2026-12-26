import os,time,requests
import pandas as pd
from concurrent.futures import ThreadPoolExecutor
os.makedirs('data/raw/gaia-epoch',exist_ok=True)
def one(sid):
 p=f'data/raw/gaia-epoch/{sid}.csv'
 if os.path.exists(p) and os.path.getsize(p)>200: return sid
 for i in range(15):
  try:
   r=requests.get('https://gea.esac.esa.int/data-server/data',params=dict(RETRIEVAL_TYPE='EPOCH_PHOTOMETRY',ID=str(sid),RELEASE='Gaia DR4',DATA_STRUCTURE='DATAMODEL_GAIA',FORMAT='csv',VALID_DATA='false'),timeout=120)
   if r.status_code==200 and r.content.startswith(b'solution_id'):
    open(p,'wb').write(r.content); return sid
  except Exception: pass
  time.sleep(4+2*i)
 return None
if __name__=='__main__':
 d=pd.read_csv('negative-results/planetary-collision/dippers.csv')
 d['dip']=d.max_mag_g_fov-d.median_mag_g_fov
 d=d[(d.trimmed_range_mag_g_fov>=.12)&(d.dip<=1.5)&(d.MG>=0.5+2.8*d.bp_rp)&(d.MG<=3.5+3.2*d.bp_rp)]
 print('targets',len(d),flush=True); d.to_csv('negative-results/planetary-collision/targets.csv',index=False)
 with ThreadPoolExecutor(10) as ex:
  done=[]
  for i,x in enumerate(ex.map(one,d.source_id.tolist()),1):
   done.append(x)
   if i%250==0: print(i,sum(y is not None for y in done),flush=True)
 print('fetched',sum(x is not None for x in done),'/',len(done))
