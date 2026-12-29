from validation import *
def apply(block,radius,speed,longitude,epoch=REF[0]):
 z=block['z']
 # 0.2 degree samples, smooth along the rate-slice arc
 w=np.isfinite(z)
 q=gaussian_filter1d(w.astype(float),1.3,mode='wrap')
 flux=gaussian_filter1d(np.nan_to_num(z),1.3,mode='wrap')/q.clip(.05)
 flux[q<.85]=np.nan
 mu=np.nanmedian(flux,axis=-1,keepdims=True)
 sd=mad(flux,axis=-1,keepdims=True)
 y=((flux-mu)/sd).clip(-5,5)
 phases=np.mod(longitude+(block['a']-epoch)*speed,360.)
 idx=(radius-block['rr'][0])/np.diff(block['rr'])[0]
 n=z.shape[-1]
 x=np.arange(n*2)/2
 coords=[np.full(len(x),idx),(x[None,:]+phases[:,None]*(n/360))%n]
 samp=np.array([map_coordinates(row,[coords[0],xi],order=1,mode="grid-wrap") for row,xi in zip(y,coords[1])])
 return np.stack([np.nansum(samp,axis=0),np.isfinite(samp).sum(axis=0)])
def scores(raw):
 val,count=raw
 k=count>=max(1.,count.max()*.33)
 s=np.where(k,val/np.sqrt(count.clip(1)),np.nan)
 return (s-np.nanmedian(s))/mad(s)
def test(blocks,show=True):
 mx=[]
 for i,r,n in zip(TURN,DIST,RATE):
  a=np.array([apply(g,r,n,PHASE[0]) for g in blocks])
  z=scores(a.sum(0))
  m=len(a)//2
  h=[scores(group.sum(0)) for group in (a[:m],a[m:])]
  best=np.nanargmax(z)
  dx=np.arange(-30,31,dtype=int)
  if np.any(np.isfinite(z[dx])):j=dx[np.nanargmax(z[dx])]
  else:j=0
  if show:print(i,'N',int(a[:,1,0].sum()),'score',np.round([z[0],h[0][0],h[1][0]],2),'near',j*.1,np.round(z[j],2),'max',np.round([best*.1,z[best]],2),'pos',np.round(a[:,0,0]/np.sqrt(a[:,1,0].clip(1)),1))
  mx.append(z)
 s=np.nanmax(mx,axis=0)
 print('p',np.sum(s>=s[0]),np.isfinite(s).sum())
 return np.array(mx)
if __name__=='__main__':
 obs=[]
 for r in fields():
  if (C/(r+'-raw9.npy')).exists():
   q=cache(r)
   print(r,'fix',q['fix'].round(2),'noise',q['noise'].round(3),'H',q['h'][-1,:,1:3].astype(int).tolist())
   obs.append(q)
 if len(obs)==10:test(obs)
