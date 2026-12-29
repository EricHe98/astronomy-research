"""Fit cross-validated distortion plates and five-parameter sky trajectories."""
import numpy as np
import pandas as pd
from pathlib import Path
LENS='5853498713190525696'
S1,S2='5853498713199899264','5853498713190524032'
def load(slope=True):
 return pd.concat([pd.read_csv(p,dtype={'source_id':str}) for p in sorted(Path('../../data/cache/lens',('slope' if slope else 'flat')).glob('*.csv'))],ignore_index=True)

def feature(d,model):
 pos=d[['me','mn']].values/4e4 if 'wcs' in model else (d[['gx','gy']].values-1024)/1e3
 x,y=pos.T
 return np.column_stack([np.ones(len(x)),x,y]+([x*x,y*y,x*y] if 'quad' in model else []))

def calibrate(data,model='gdc',split=5):
 out=[]
 for frame,d in data.groupby('frame'):
  d=d.copy()
  idx=d.source_id.isin([S1,S2,LENS]).values
  folds=d.source_id.map(lambda s:(int(s)//128)%split).values.copy()
  folds[idx]=-1
  E=d[['E','N']].values
  lens=E[d.source_id==LENS][0]
  d[['le','ln']]=np.tile(lens,(len(d),1))
  sep=np.maximum(30,d.sep.values)
  expected=E+8.144*.12*767*(E-lens)/sep[:,None]**2
  usable=(d.flux>1000)&(d.flux<270000)&(d.bad==0)&(d.q<.20)&(d.dist<1.9)&(d.sig<.045)
  ref=usable&(d.ruwe<1.35)&(d.parallax_error<.55)&(d.neighbor>800)&(d.sep>3000)&(d.ipd_frac_multi_peak<=1)&~idx
  X=feature(d,model)
  pred=np.full_like(E,np.nan)
  count=np.zeros(len(d))
  for g in range(-1,split):
   train=ref.values&(folds!=g)
   if train.sum()<15:continue
   w=train.astype(float)
   for j in range(6):
    coef=np.linalg.lstsq(X*w[:,None],expected*w[:,None],rcond=None)[0]
    residual=np.linalg.norm(X@coef-expected,axis=1)
    scale=max(1.3,np.median(residual[train])*1.8)
    w=train/np.sqrt(1+(residual/scale)**4)
   sel=folds==g
   pred[sel]=X[sel]@coef
   count[sel]=(w>.4).sum()
  d[['east','north']]=pred
  d['ref']=ref;d['ntie']=count;d['good']=usable&(count>=14)
  d['re']=d.east-d.E;d['rn']=d.north-d.N
  out.append(d)
 return pd.concat(out,ignore_index=True)
