import sys,time,requests,io,os
import pandas as pd
def async_q(sql):
 r=requests.post('https://gea.esac.esa.int/tap-server/tap/async',data={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':sql},timeout=120,allow_redirects=False)
 loc=r.headers['Location']; loc=loc if loc.startswith('http') else 'https://gea.esac.esa.int'+loc
 requests.post(loc+'/phase',data={'PHASE':'RUN'},timeout=60)
 for i in range(120):
  time.sleep(10); p=requests.get(loc+'/phase',timeout=60).text.strip()
  if p in ('COMPLETED','ERROR','ABORTED'): break
 print(p,flush=True)
 if p!='COMPLETED': print(requests.get(loc,timeout=60).text[-1200:]); return None
 return pd.read_csv(io.StringIO(requests.get(loc+'/results/result',timeout=300).text))
cols="source_id,num_selected_g_fov,min_mag_g_fov,max_mag_g_fov,median_mag_g_fov,range_mag_g_fov,trimmed_range_mag_g_fov,std_dev_mag_g_fov,skewness_mag_g_fov,mad_mag_g_fov,iqr_mag_g_fov,outlier_median_g_fov,time_duration_g_fov"
# split by source_id first digit-ish ranges to beat 60s + 50k limit
edges=[0,1000000000000000000,2000000000000000000,3000000000000000000,4000000000000000000,5000000000000000000,6000000000000000000,6500000000000000000,7000000000000000000]
os.makedirs('data/raw/gaia-epoch', exist_ok=True)
out=[]
for a,b in zip(edges[:-1],edges[1:]):
 p=f"data/raw/gaia-epoch/dippers-{a}.csv"
 if os.path.exists(p): d=pd.read_csv(p); print(a,'cache',len(d)); out.append(d); continue
 sql=f"""SELECT {cols} FROM gaiadr4.vari_summary WHERE source_id>={a} AND source_id<{b}
 AND num_selected_g_fov>=40 AND max_mag_g_fov-median_mag_g_fov>=0.18 AND median_mag_g_fov-min_mag_g_fov<=0.12
 AND skewness_mag_g_fov>=1.2 AND mad_mag_g_fov<=0.06 AND median_mag_g_fov<16.5
 AND in_vari_eclipsing_binary='false' AND in_vari_yso='false' AND in_vari_long_period_variable='false'"""
 d=async_q(sql); print(a,None if d is None else d.shape,flush=True)
 if d is not None: d.to_csv(p,index=False); out.append(d)
if len(out) != len(edges)-1:
 raise RuntimeError("Missing Gaia variability chunk, refusing partial survey")
for a,b,d in zip(edges[:-1],edges[1:],out,strict=True):
 assert 0 < len(d) < 50000 and d.source_id.is_unique and ((d.source_id >= a)&(d.source_id < b)).all(), (a,b,len(d))
o=pd.concat(out)
assert len(o)==124775 and o.source_id.is_unique, "Check release, truncation and cached chunks"
print('total',len(o)); o.to_csv('data/raw/gaia-epoch/dippers-vari.csv',index=False); print(o.describe().T)
import sys,time,os
sys.path.insert(0,'negative-results/planetary-collision')
import pandas as pd, numpy as np
from gaia import q
from concurrent.futures import ThreadPoolExecutor
v=pd.read_csv('data/raw/gaia-epoch/dippers-vari.csv')
# tighter prefilter? keep all 112k ids but query source
ids=v.source_id.tolist(); chunks=[ids[i:i+1000] for i in range(0,len(ids),1000)]
def one(kc):
 k,c=kc; p=f'data/raw/gaia-epoch/src-{k}.csv'
 if os.path.exists(p): return p
 sql=f"SELECT source_id,ra,dec,parallax,parallax_error,phot_g_mean_mag,bp_rp,ruwe,phot_bp_mean_mag,phot_rp_mean_mag FROM gaiadr4.gaia_source WHERE source_id IN ({','.join(map(str,c))})"
 d=q(sql); d.to_csv(p,index=False); print(k,len(d),flush=True); return p
with ThreadPoolExecutor(8) as ex: ps=list(ex.map(one,enumerate(chunks)))
assert len(ps)==len(chunks)
parts=[]
for c,path in zip(chunks,ps,strict=True):
 d=pd.read_csv(path)
 assert d.source_id.is_unique and set(d.source_id).issubset(c), path
 parts.append(d)
g=pd.concat(parts)
print('source',len(g))
o=v.merge(g,on='source_id'); o['MG']=o.phot_g_mean_mag+5*np.log10(o.parallax.clip(lower=1e-6))-10
o.to_csv('data/raw/gaia-epoch/dippers-joined.csv',index=False)
m=o[(o.parallax>1)&(o.parallax_error/o.parallax<0.1)&(o.phot_g_mean_mag<16)&o.bp_rp.between(.2,1.5)&o.MG.between(2,8)]
assert len(m)==12834, 'Unexpected main-sequence count'
print('MS',len(m)); m.to_csv('negative-results/planetary-collision/dippers.csv',index=False)
print(m.sort_values('max_mag_g_fov',ascending=False).head(20).to_string())
print('HD166191?',4066318531598567424 in set(m.source_id),4066318531598567424 in set(o.source_id))
print(m[m.source_id==4066318531598567424].to_string())
