from obtain import *
def headers(root):
 f=C/(root+".head")
 if not f.exists():
  stream=io.BytesIO(get(root+'_cal.fits',0,2880*40-1))
  ph=fits.Header.fromfile(stream)
  sc=fits.Header.fromfile(stream)
  assert sc['EXTNAME']=='SCI'
  f.write_bytes(stream.getvalue()[:stream.tell()])
 with f.open('rb') as s:
  ph=fits.Header.fromfile(s)
  sc=fits.Header.fromfile(s)
 return ph,sc
def where(root):
 ph,sc=headers(root)
 w=WCS(sc,fix=False)
 xy=np.array(w.all_world2pix(sc['MT_RA'],sc['MT_DEC'],0,quiet=True))
 return xy,ph,sc
def context(root):
 try:
  xy,ph,sc=where(root)
  bound=np.min(np.r_[xy,[sc['NAXIS1'],sc['NAXIS2']]-xy])
  if bound>-200:print(root,xy.round(1),ph.get('APERNAME'),ph['SUBARRAY'],ph['FILTER'],ph['EXPSTART'],ph['NGROUPS'],ph['NINTS'],flush=True)
  return bound
 except Exception as e:
  print(root,type(e).__name__,str(e)[:90],flush=True)
def manifest():
 return sorted(set([r for key,r in json.loads((C/'list.json').read_bytes())]))
if __name__=='__main__':
 roots=[s for s in manifest() if s.startswith('jw0897500') and int(s[7:10])>=5]
 print(len(roots))
 with ThreadPoolExecutor(5) as pool:results=list(pool.map(context,roots))
 print(len(results),sum(z is None for z in results))

def infield(r):
 xy,ph,sc=where(r)
 return np.min(np.r_[xy,[sc['NAXIS1'],sc['NAXIS2']]-xy])>-160
def fields():
 return [s for s in manifest() if s.startswith('jw0897500') and int(s[7:10])>=5 and infield(s)]
def bbox(xy,n):
 x,y=np.rint(xy).astype(int)
 return (max(0,x-172),max(0,y-172),min(n,x+172),min(n,y+172))
def chunk(root):
 xy,h,sc=where(root)
 n=root+'_uncal.fits'
 ph,t=hdr(n);s,q=hdr(n,t,4)
 side=s['NAXIS1'];nread=s['NAXIS3']
 assert s['BITPIX']==16 and s['BZERO']==32768 and s['NAXIS2']==side and s['NAXIS4']==1
 x,y,X,Y=bbox(xy,side)
 for j in range(10):
  f=C/(root+f'-raw{j}.npy')
  if f.exists():continue
  rows=nread//10
  idx=q+2*side*side*j*rows
  if side==320:
   r=get(n,idx,idx+2*side*side*rows-1)
   a=np.frombuffer(r,'>i2').reshape(rows,side,side)[:,y:Y,x:X]
  else:
   def read(i):
    u=idx+2*side*(side*i+y)
    return np.frombuffer(get(n,u,u+2*side*(Y-y)-1),'>i2').reshape(Y-y,side)[:,x:X]
   a=np.array([read(i) for i in range(rows)])
  np.save(f,(a.astype('i4')+32768).astype('u2'))
  if j in [0,4,9]:print(root,'chunk',j,flush=True)
 rate=C/(root+'-slope.npz')
 if not rate.exists():
  name=root+'_rateints.fits'
  p,t=hdr(name);im,j=hdr(name,t,5)
  start=j+y*side*4
  z=np.frombuffer(get(name,start,start+4*side*(Y-y)-1),'>f4').reshape(Y-y,side)[:,x:X]
  np.savez_compressed(rate,v=z)
def take(s):
 try:chunk(s);return True
 except Exception as e:print('error',s,repr(e)[:200],flush=True);return False
def raw():
 with ThreadPoolExecutor(5) as pool:assert all(list(pool.map(take,fields())))
