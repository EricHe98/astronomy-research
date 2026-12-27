from pathlib import Path
import io,zipfile,requests,hashlib
from astropy.io import fits
import numpy as np,pandas as pd
from concurrent.futures import ThreadPoolExecutor
HERE=Path(__file__).resolve().parent
C=HERE.parents[1]/'data/cache/outbursts'
def cut(job):
 name,ra,dec,sector,n=job
 p=C/f'{name}_{sector}.fits'
 if p.exists():return p
 for i in range(2):
    try:
        r=requests.get('https://mast.stsci.edu/tesscut/api/v0.1/astrocut',params=dict(ra=ra,dec=dec,x=n,y=n,units="px",sector=sector),timeout=(18,145))
        r.raise_for_status()
        with zipfile.ZipFile(io.BytesIO(r.content)) as z:
            k,=[k for k in z.namelist() if k.endswith('.fits')]
            chunk=z.read(k)
            assert chunk.startswith(b'SIMPLE')
            p.write_bytes(chunk)
            print(p.name,len(chunk));return p
    except Exception as e:print(p.name,str(e)[:80])
import json
targets={'kl':(291.159333,59.696231),'cr':(207.229937,7.959982),'in':(318.3118,25.2335),'zt':(264.0748,75.3563)}
def coverage(pair):
 k,pos=pair
 p=C/(k+'.json')
 if not p.exists():
    r=requests.get("https://mast.stsci.edu/tesscut/api/v0.1/sector",params=dict(ra=pos[0],dec=pos[1]),timeout=40);r.raise_for_status();p.write_bytes(r.content)
 return [int(r['sector']) for r in json.loads(p.read_text())['results']]

def download(names,start=27,end=1000):
 C.mkdir(parents=True,exist_ok=True)
 jobs=[(k,*targets[k],n,7) for k in names for n in coverage((k,targets[k])) if start<=n<end]
 with ThreadPoolExecutor(4) as t:list(t.map(cut,jobs))
