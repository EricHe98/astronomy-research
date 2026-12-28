"""Rebuild cache from official IUE and HST products only."""
import gzip
from pathlib import Path
import requests
import time
import csv
from concurrent.futures import ThreadPoolExecutor
C=Path('../../data/cache')
URL='https://mast.stsci.edu/api/v0.1/Download/file/'
def targets():
 with open('targets.csv') as f:return list(csv.DictReader(f))
def download(pair):
 name,uri=pair
 cache=C/name
 if cache.exists():return
 for i in range(4):
  try:
   if uri.startswith('mast:IUE') and i%2:
    r=requests.get('https://archive.stsci.edu/'+uri.split('/url/')[1],timeout=(12,90))
   else:
    r=requests.get(URL,params={'uri':uri},timeout=(12,90))
   r.raise_for_status()
   raw=r.content
   if raw[:2]==b'\x1f\x8b':raw=gzip.decompress(raw)
   if not raw.startswith(b'SIMPLE'):raise ValueError('Unexpected data product')
   tmp=cache.with_suffix(cache.suffix+'.part')
   tmp.write_bytes(raw);tmp.replace(cache);return
  except (requests.RequestException,OSError,ValueError) as e:
   if i==3:raise
   print(name,str(e)[:95],flush=True)
   time.sleep(3*(1+i))

def iueurl(name):
 return name+'.mxhi',f'mast:IUE/url/pub/iue/data/swp/{int(name[3:])//1000}000/{name}.mxhi.gz'

def fetch(pairs):
 C.mkdir(exist_ok=True,parents=True)
 with ThreadPoolExecutor(2) as pool:list(pool.map(download,pairs))
