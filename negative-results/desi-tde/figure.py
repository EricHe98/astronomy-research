"""Spectra and cleaned light curves for the deciding objects."""
import os, sys
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np, pandas as pd
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from plots import cached
from exposures import cleaned
HERE=os.path.dirname(os.path.abspath(__file__))
v=pd.read_csv(os.path.join(HERE,'vetted.csv'))
objs=[(39628007786155359,'rank 1: SN Ia 2021aexj, DESI z=0.020 (true 0.059)'),(39627842551552063,'rank 2: fast unreported flare'),(39633493369555948,'rank 3: known TDE 2022emf'),(39628036651352323,'rank 18: SN Ib/c 2021too')]
sp=cached({(int(r.targetid),r.survey) for r in v[v.targetid.isin([x[0] for x in objs])].itertuples()})
fig,axes=plt.subplots(4,2,figsize=(13,10))
for i,(tid,title) in enumerate(objs):
 r=v[v.targetid==tid].iloc[0]; w,f,iv,m=sp[(tid,r.survey)]; w=w/(1+r.z)
 good=(m==0)&(iv>0)&(w>3600)&(w<7300); bins=np.arange(3600,7300,8); idx=np.digitize(w[good],bins)
 bx=[bins[j] for j in range(len(bins)) if (idx==j).any()]; by=[np.median(f[good][idx==j]) for j in range(len(bins)) if (idx==j).any()]
 ax=axes[i,0]; ax.plot(bx,by,lw=.8,color='k')
 for x in [4686,4861,5007,6563]: ax.axvline(x,color='tab:red',lw=.6,alpha=.6)
 ax.set_title(title if i==0 else f'{title}, z={r.z:.3f}',loc='left'); ax.set_xlabel('rest wavelength (Angstrom)')
 ax=axes[i,1]; d=cleaned(pd.read_csv(os.path.join(HERE,'..','..','data','raw','ztf',f'lead-{tid}.csv')),r.target_ra,r.target_dec)
 for b,c in [('zg','tab:green'),('zr','tab:red'),('zi','tab:purple')]:
  x=d[d.filtercode==b]; ax.errorbar(x.mjd,x.mag,yerr=x.magerr,fmt='.',ms=2,alpha=.5,color=c,label=b)
 ax.axvspan(r.min_mjd,r.max_mjd,color='k',lw=2); ax.invert_yaxis(); ax.legend(fontsize=8,ncol=3); ax.set_xlim(r.mean_mjd-500,r.mean_mjd+500); ax.set_xlabel('MJD'); ax.set_ylabel('mag')
fig.tight_layout(); fig.savefig(os.path.join(HERE,'figure.png'),dpi=150)
