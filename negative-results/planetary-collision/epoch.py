import requests,io,time,os
import pandas as pd
def epoch(ids):
 args=dict(RETRIEVAL_TYPE='EPOCH_PHOTOMETRY',ID=','.join(map(str,ids)),RELEASE='Gaia DR4',DATA_STRUCTURE='DATAMODEL_GAIA',FORMAT='csv',VALID_DATA='false')
 for i in range(12):
  try:
   r=requests.get('https://gea.esac.esa.int/data-server/data',params=args,timeout=300)
   if r.status_code==200 and r.content.startswith(b'solution_id'): return pd.read_csv(io.BytesIO(r.content))
  except Exception: pass
  time.sleep(8)
 raise RuntimeError(ids)
if __name__=='__main__':
 ids=[5593847908340254848,5539970601632026752,4066318531598567424]
 d=epoch(ids); print(d.shape,d.columns.tolist()); d.to_csv('data/raw/gaia-benchmarks.csv',index=False)
