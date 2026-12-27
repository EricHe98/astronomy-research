import requests,io,time
import pandas as pd
def q(sql):
 for i in range(12):
  try:
   r=requests.post('https://gea.esac.esa.int/tap-server/tap/sync',data={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':sql},timeout=300)
   if r.status_code==200 and ',' in r.text[:200]: return pd.read_csv(io.StringIO(r.text))
  except Exception: pass
  time.sleep(8)
 raise RuntimeError(sql)
BENCH=[('Gaia-GIC-1',116.85475,-34.1590),('ASASSN-21qj',123.84708,-38.98981),('HD166191',272.62755,-23.56706)]
if __name__=='__main__':
 for n,ra,dec in BENCH:
  d=q(f"SELECT TOP 20 source_id,ra,dec,parallax,parallax_error,phot_g_mean_mag,bp_rp,phot_variable_flag,ruwe FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.005))")
  d['sep']=((d.ra-ra)**2+(d.dec-dec)**2)**.5*3600; print(n); print(d.sort_values('sep').head(5).to_string())
