import os,time,io,requests
import pandas as pd, numpy as np
GATOR="https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
TAP="https://irsa.ipac.caltech.edu/TAP/sync"
NEO="ra,dec,mjd,scan_id,frame_num,nb,cc_flags,ph_qual,qual_frame,qi_fact,saa_sep,moon_masked,w1mpro,w1sigmpro,w1rchi2,w1sat,w2mpro,w2sigmpro,w2rchi2,w2sat"
OLD="ra,dec,mjd,source_id_mf,frame_id,nb,cc_flags,qi_fact,saa_sep,moon_masked,w1mpro_ep,w1sigmpro_ep,w1rchi2_ep,w2mpro_ep,w2sigmpro_ep,w2rchi2_ep,w3mpro_ep,w3sigmpro_ep,w4mpro_ep,w4sigmpro_ep"
os.makedirs('data/raw/wise-collision',exist_ok=True)
def get(url,params,path,marker):
 if os.path.exists(path) and os.path.getsize(path)>100: return open(path,'rb').read()
 for i in range(8):
  try:
   r=requests.get(url,params=params,timeout=(20,240)); r.raise_for_status()
   if marker.encode() in r.content[:20000].lower():
    open(path,'wb').write(r.content); return r.content
  except Exception as e: print('retry',path,type(e).__name__,flush=True)
  time.sleep(5+5*i)
 return b''
def wise(key,ra,dec):
 from astropy.table import Table
 pos=f"{ra:.8f} {dec:+.8f}"
 raw=get(GATOR,dict(catalog="neowiser_p1bs_psd",spatial="Cone",objstr=pos,radius="6",radunits="arcsec",outfmt="1",selcols=NEO),f'data/raw/wise-collision/neo-{key}.tbl','w1mpro')
 sql=(f"SELECT {OLD} FROM allwise_p3as_mep WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.8f},{dec:.8f},0.00166667))")
 old=b''  # AllWISE catalogue below carries 2010 W1-W4; multiepoch TAP was unreliable
 out={}
 try: out['neo']=Table.read(io.BytesIO(raw),format='ascii.ipac').to_pandas() if raw else pd.DataFrame()
 except Exception: out['neo']=pd.DataFrame()
 try: out['old']=pd.read_csv(io.BytesIO(old)) if old else pd.DataFrame()
 except Exception: out['old']=pd.DataFrame()
 # 2MASS + AllWISE catalog via VizieR Harvard
 for name,src,fields in [('2mass',"II/246/out","_r,2MASS,RAJ2000,DEJ2000,Jmag,e_Jmag,Hmag,e_Hmag,Kmag,e_Kmag,Qflg"),('allwise',"II/328/allwise","_r,AllWISE,RAJ2000,DEJ2000,W1mag,e_W1mag,W2mag,e_W2mag,W3mag,e_W3mag,W4mag,e_W4mag,ccf,var")]:
  raw=get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",{"-source":src,"-c":f"{ra} {dec:+.7f}","-c.rs":"10","-out.max":50,"-out":fields,"-sort":"_r"},f'data/raw/wise-collision/{name}-{key}.tsv','#table')
  try:
   lines=[l for l in raw.decode(errors='ignore').splitlines() if l.strip() and not l.startswith('#')]
   out[name]=pd.read_csv(io.StringIO("\n".join(lines[:1]+lines[3:])),sep='\t',skipinitialspace=True) if len(lines)>3 else pd.DataFrame()
  except Exception: out[name]=pd.DataFrame()
 return out
def visits(d,ra,dec,tcol='mjd'):
 # keep nearest source per frame-ish: dist col if present else compute
 if len(d)==0: return d
 if 'dist' not in d: d=d.assign(dist=np.hypot((d.ra-ra)*np.cos(np.deg2rad(dec)),d.dec-dec)*3600)
 d=d[d.dist<3].sort_values(['dist'])
 if 'scan_id' in d: d=d.drop_duplicates(['scan_id','frame_num'])
 return d.sort_values(tcol)
if __name__=='__main__':
 bench=[('HD166191',272.626386,-23.566932),('ASASSN-21qj',123.847021,-38.989771),('Gaia-GIC-1',116.854733,-34.158983)]
 for k,ra,dec in bench:
  o=wise(k,ra,dec); print('\n',k,{x:len(y) for x,y in o.items()})
  for x in ('2mass','allwise'):
   if len(o[x]): print(x,o[x].head(3).to_string())
  neo=visits(o['neo'],ra,dec); old=visits(o['old'],ra,dec)
  if len(old): print('OLD',old.mjd.min(),old.mjd.max(),old[['w1mpro_ep','w2mpro_ep','w3mpro_ep','w4mpro_ep']].median().round(3).tolist(),'n',len(old))
  if len(neo):
   neo=neo.assign(yr=1858.5+neo.mjd/365.25)
   # bin by 120d
   neo['bin']=(neo.mjd//120)
   print(neo.groupby('bin').agg(mjd=('mjd','median'),yr=('yr','median'),n=('mjd','size'),w1=('w1mpro','median'),w2=('w2mpro','median'),e2=('w2sigmpro','median')).round(3).to_string())
