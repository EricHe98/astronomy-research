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
