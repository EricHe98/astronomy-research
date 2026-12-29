from pathlib import Path
import io,json,time,requests
from astropy.io import fits
import numpy as np
C=Path('../../data/cache/ura')
def get(name,start,end):
 for attempt in range(5):
  try:
   r=requests.get("https://mast.stsci.edu/api/v0.1/Download/file/",params={'uri':'mast:JWST/product/'+name},headers={'Range':f'bytes={start}-{end}','Accept-Encoding':'identity'},timeout=(15,65),stream=True)
   with r:
    assert r.status_code==206 and r.headers.get('Content-Range','').startswith(f'bytes {start}-{end}/'),(r.status_code,r.headers.get('Content-Range'))
    assert len(r.content)==end-start+1
    return r.content
  except (AssertionError,requests.RequestException) as e:
   if attempt==4:raise
   time.sleep(1+attempt*2)
def hdr(name,start=0,count=22):
 s=io.BytesIO(get(name,start,start+2880*count-1))
 h=fits.Header.fromfile(s)
 return h,start+s.tell()

from astropy.wcs import WCS
from concurrent.futures import ThreadPoolExecutor
roots=[f'jw{p:05d}001001_0210{part}_{j:05d}_nrcb1' for p,part,num in [(6379,1,5),(6379,3,5),(9482,1,6)] for j in range(1,num+1)]

def next_ext(h,st):
 n=int(np.prod([h['NAXIS'+str(j+1)] for j in range(h['NAXIS'])]))
 return st+2880*((n*(abs(h['BITPIX'])//8)+2879)//2880)

def frames(root):
 f=C/(root+'.npz')
 if f.exists():return
 n=root+'_rateints.fits'
 cal=root+'_cal.fits'
 ph,s=hdr(cal)
 sc,s=hdr(cal,s)
 assert ph['FILTER']=='F150W2' and ph['DETECTOR']=='NRCB1'
 w=WCS(sc,fix=False)
 xy=np.array(w.all_world2pix(sc['MT_RA'],sc['MT_DEC'],0))
 x,y=np.rint(xy).astype(int)
 half=224
 p,s=hdr(n)
 h,ss=hdr(n,s,5)
 e,es=hdr(n,next_ext(h,ss),4)
 q,qs=hdr(n,next_ext(e,es),4)
 t,ts=hdr(n,next_ext(q,qs),4)
 assert h['EXTNAME']=='SCI' and q['EXTNAME']=='DQ' and q['BZERO']==2**31
 assert h['NAXIS1']==h['NAXIS2']==2048 and h['NAXIS3']==10
 assert min(x,y,2048-x,2048-y)>half,(root,x,y)
 assert t['EXTNAME']=='INT_TIMES' and t['NAXIS1']==52 and t['NAXIS2']==10
 times=np.frombuffer(get(n,ts,ts+519),dtype=[('index','>i4'),('t','>f8',(6,))])
 assert np.array_equal(times['index'],np.arange(1,11))
 def strip(k,j):
  pos=k+4*2048*(2048*j+y-half)
  z=get(n,pos,pos+4*2048*2*half-1)
  cut=np.frombuffer(z,'>f4' if k==ss else '>u4').reshape(2*half,2048)[:,x-half:x+half].copy()
  return cut.astype('f4') if k==ss else np.bitwise_xor(cut,np.uint32(2**31))
 arr=[];dq=[]
 for j in range(10):
  binfile=C/(root+f'-{j}.npz')
  if not binfile.exists():
   np.savez_compressed(binfile,s=strip(ss,j),q=strip(qs,j))
  with np.load(binfile) as d:
   arr.append(d['s']);dq.append(d['q'])
 np.savez_compressed(f,s=np.stack(arr),q=np.stack(dq),ctr=xy,org=[x-half,y-half],
  t=times['t'].astype(float)[:,:3],cal=sc.tostring(),p=ph.tostring())
 print('saved',root,xy,flush=True)
def fetch():
 C.mkdir(parents=True,exist_ok=True)
 def task(root):
  try:frames(root)
  except Exception as ex:print('failed',root,repr(ex),flush=True);return False
  return True
 with ThreadPoolExecutor(4) as pool:
  assert all(list(pool.map(task,roots)))
if __name__=='__main__':fetch()
