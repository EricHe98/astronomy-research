from reserve import *
def aux():
 return [s for s in manifest() if not s.startswith("jw08975") or int(s[7:10])<5]
def check():
 # The subarray offset changes with every dither. Check every detector.
 with ThreadPoolExecutor(3) as pool:
  q=list(pool.map(context,aux()))
 print('incomplete',sum(v is None for v in q))
if __name__=="__main__":check()
def older(root):
 f=C/(root+'-short.npz')
 if f.exists():return
 xy,ph,sc=where(root)
 n=root+'_rateints.fits'
 p,s=hdr(n)
 h,ss=hdr(n,s,5)
 e,es=hdr(n,next_ext(h,ss),4)
 q,qs=hdr(n,next_ext(e,es),4)
 t,ts=hdr(n,next_ext(q,qs),4)
 assert h['EXTNAME']=='SCI' and q['EXTNAME']=='DQ' and q['BZERO']==2**31
 side=h['NAXIS1'];nt=h['NAXIS3']
 assert h['NAXIS2']==side and nt==ph['NINTS']
 assert t['EXTNAME']=='INT_TIMES' and t['NAXIS1']==52 and t['NAXIS2']==nt
 times=np.frombuffer(get(n,ts,ts+52*nt-1),dtype=[('index','>i4'),('t','>f8',(6,))])
 assert np.array_equal(times['index'],np.arange(1,nt+1))
 x,y,X,Y=bbox(xy,side)
 def strip(k,j):
  pos=k+4*side*(side*j+y)
  z=get(n,pos,pos+4*side*(Y-y)-1)
  cut=np.frombuffer(z,'>f4' if k==ss else '>u4').reshape(Y-y,side)[:,x:X].copy()
  return cut.astype('f4') if k==ss else np.bitwise_xor(cut,np.uint32(2**31))
 arr=np.stack([strip(ss,j) for j in range(nt)])
 dq=np.stack([strip(qs,j) for j in range(nt)])
 np.savez_compressed(f,s=arr,q=dq,ctr=xy,org=[x,y],t=times['t'].astype(float)[:,1],cal=sc.tostring(),p=ph.tostring())
 print(root,'saved',arr.shape,flush=True)
def maybe(r):
 try:
  if infield(r):older(r)
  return True
 except Exception as e:print('error',r,repr(e)[:170],flush=True);return False
def fetch_earlier():
 with ThreadPoolExecutor(3) as pool:assert all(list(pool.map(maybe,aux())))

def index(r):
 if r.startswith('jw02739003'):return 3
 if r.startswith('jw02739011'):return 4
 if r.startswith('jw02768'):return 4+int(r[7:10])
 if r.startswith('jw06379'):return 8
 if r.startswith('jw08975'):return 9
 raise ValueError(r)
def extra(r):
 from validation import mapping, WCS, Time, geometry,center_part, sample,smooth,mad,map_coordinates
 d=dict(np.load(C/(r+'-short.npz')))
 k=index(r)
 w=WCS(fits.Header.fromstring(str(d['cal'])),fix=False)
 t=Time(d['t'],format='mjd',scale='utc').tdb.mjd
 a,b,S=geometry(k,t)
 m=mapping(d,w,b,S)
 v=np.where((d['q']&~np.uint32(4))==0,d['s'],np.nan)
 if min(v.shape[1:])<100:raise ValueError('partial outer sliver, no independent ring center')
 fix,h=center_part({**d,'s':v},w,b,S)
 if np.linalg.norm(fix)>5:raise ValueError(str(fix)+' failed inner ring solution')
 rr=np.arange(54400.,57901.,175)
 phi=np.arange(1800)*np.pi/900
 pos=sample(None,None,b.mean(),S.mean(axis=0),rr[:,None],phi[None,:],fix,m)
 def polar(v):
  return np.stack([map_coordinates(u,pos.transpose(2,0,1)[::-1],order=1,cval=np.nan) for u in v])
 from scipy.ndimage import gaussian_filter
 if len(v)>=4:z=v-np.nanmedian(v,axis=0)
 else:
  # single-frame dithers, subtract a smooth local background from each
  wgt=np.isfinite(v)
  z=v-gaussian_filter(np.nan_to_num(v),(0,2.6,2.6))/gaussian_filter(wgt.astype('f4'),(0,2.6,2.6)).clip(.1)
 noise=mad(polar(z),axis=(1,2),keepdims=True)
 v=smooth(np.clip(z/noise,-5,5),np.isfinite(z))
 p=fits.Header.fromstring(str(d['p']))
 return dict(a=a,b=b,S=S,m=m,fix=fix,h=h,z=polar(v),t=t,rr=rr,noise=noise.ravel(),filt=p['FILTER'] if p['PUPIL']=='CLEAR' else p['PUPIL'])
def other(r):
 f=C/(r+'-aux.npz')
 if not f.exists():np.savez_compressed(f,**extra(r))
 return dict(np.load(f))
def access(k):
 results=[]
 for r in aux():
  if index(r)!=k or not (C/(r+'-short.npz')).exists():continue
  try:
   o=other(r);results.append(o)
   print(r,str(o['filt']),o['fix'].round(2),np.round(o['noise'].mean(),3),'H',o['h'][-1,:2,1:3].round().astype(int).tolist(),flush=True)
  except Exception as e:print('skip',r,repr(e)[:120])
 return sorted(results,key=lambda v:v['t'].mean())
