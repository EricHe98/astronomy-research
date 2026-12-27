from pathlib import Path
import requests,pandas as pd,numpy as np
from concurrent.futures import ThreadPoolExecutor
HERE=Path(__file__).resolve().parent
C=HERE.parents[1]/'data/cache/scars'
def get(s):
 p=C/(str(s)+'.csv')
 if p.exists():return
 for retry in range(3):
    try:
        r=requests.get('https://gea.esac.esa.int/data-server/data',params=dict(RETRIEVAL_TYPE="EPOCH_PHOTOMETRY",ID=str(s),RELEASE="Gaia DR4",DATA_STRUCTURE="DATAMODEL_GAIA",FORMAT="csv",VALID_DATA="false"),timeout=55)
        if r.content.startswith(b'solution_id'):
            p.write_bytes(r.content);print(s,len(r.content));return
        print(s,r.status_code,r.text[:95])
    except Exception as e:print(str(e)[:80])
def download(ids):
 C.mkdir(parents=True,exist_ok=True)
 with ThreadPoolExecutor(4) as e:list(e.map(get,ids))
