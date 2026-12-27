# Inject HD/ASASSN-like sustained dips into real quiet-ish epoch curves from the 5000 sample
import sys,os,glob
sys.path.insert(0,'negative-results/planetary-collision')
import pandas as pd, numpy as np
from classify import features
rng=np.random.default_rng(7)
files=[p for p in glob.glob('data/raw/gaia-epoch/*.csv') if os.path.basename(p)[:-4].isdigit()]
# quiet: classified? use sample files with small range
rows=[]
used=0
for p in files:
 if used>=300: break
 try: g=pd.read_csv(p)
 except: continue
 gg=g.dropna(subset=['g_mag'])
 if len(gg)<40 or gg.g_mag.max()-gg.g_mag.median()>0.12: continue
 used+=1
 for depth,dur in [(.2,150),(.4,150),(.2,400),(.6,90),(.15,250)]:
  for trial in range(3):
   h=g.copy(); t=gg.g_obs_time.values
   t0=rng.uniform(t.min()-dur/2,t.max()-dur/2)  # allow dips touching mission ends
   # trapezoid: 30d ingress/egress
   x=h.g_obs_time.values; prof=np.clip(np.minimum((x-t0)/30,(t0+dur-x)/30),0,1)*depth
   h['g_mag']=h.g_mag+prof
   f=features(h)
   # vari_summary-like stats on transits
   m=h.g_mag.dropna(); med=m.median()
   from scipy import stats
   var=(m.max()-med>=.18 and med-m.min()<=.12 and stats.skew(m)>=1.2 and np.median(np.abs(m-med))<=.06 and m.quantile(.95)-m.quantile(.05)>=.12)
   rows.append(dict(depth=depth,dur=dur,rec=bool(f and f['qual']),var=bool(var),nfaint=f['nfaint'] if f else 0,span=f['span'] if f else 0))
if used != 300: raise RuntimeError('Requires 300 quiet pilot curves, not the Stage 2 cache')
d=pd.DataFrame(rows); print('quiet curves',used)
d['both']=d.rec&d['var']; print(d.groupby(['depth','dur']).agg(n=('rec','size'),epoch=('rec','mean'),preselect=('var','mean'),both=('both','mean')).round(3).to_string())
d.to_csv('negative-results/planetary-collision/injections.csv',index=False)
