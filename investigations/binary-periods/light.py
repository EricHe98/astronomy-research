"""Secondary retrospective check on five named systems."""
from clocks import *
import requests
from astropy.timeseries import LombScargle
from concurrent.futures import ThreadPoolExecutor
names=['J0852+5142','J1557+2823','J0938+0253','J0906+0223','J1505+3300']
def get(r):
 path=C/(r.name+'.csv')
 if path.exists():return
 for _ in range(3):
    try:
        a=requests.get("https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",params=dict(POS=f"CIRCLE {r.ra} {r.dec} {2/3600}",FORMAT="csv",COLLECTION="ztf_dr24"),timeout=65)
        a.raise_for_status()
        if 'hjd' in a.text[:500].lower():
            path.write_bytes(a.content);print(r.name,len(a.content));return
        print(r.name,a.text[:130])
    except Exception as e:print(r.name,str(e)[:100])
if __name__=='__main__':
 t=pd.read_csv(C/'targets.csv')
 with ThreadPoolExecutor(4) as ex:list(ex.map(get,t[t.name.isin(names)].itertuples()))
