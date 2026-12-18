"""Check Roman light-time delays against independent JPL Horizons state vectors."""
import csv
import hashlib
import io
import json

import numpy as np
import pandas as pd
import requests
from astropy.time import Time

from m13_stamps import ROOT,position


def main():
    d=pd.read_csv(ROOT/'evidence/m13_inventory.csv').merge(pd.read_csv(ROOT/'evidence/m13_headers.csv'),
        left_on='fileSetName',right_on='dataset',validate='one_to_one')
    ref=d[d.G.eq(1)&d.optical_element.eq('F146')].sort_values('mid_mjd_utc')
    samples=[]
    for run,q in ref.groupby(ref.utc_start.str[:7]):
        samples.append(q.iloc[[0,len(q)//2,-1]])
    s=pd.concat(samples,ignore_index=True)
    t=Time(s.mid_mjd_utc,format='mjd',scale='utc')
    params=dict(format='json',COMMAND="'-211'",CENTER="'500@0'",EPHEM_TYPE='VECTORS',REF_PLANE='FRAME',
                OUT_UNITS='KM-S',VEC_TABLE='2',CSV_FORMAT='YES',TLIST="'"+', '.join(f'{v:.10f}' for v in t.tdb.jd)+"'")
    response=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params=params,timeout=60)
    response.raise_for_status(); doc=response.json()['result']
    (ROOT/'data/raw/m13_horizons_vectors.txt').write_text(doc)
    lines=list(csv.reader(io.StringIO(doc.split('$$SOE')[1].split('$$EOE')[0].strip())))
    assert len(lines)==len(s) and 'Nancy Grace Roman' in doc
    out=[]
    for i,(line,r) in enumerate(zip(lines,s.itertuples())):
        assert abs(float(line[0])-t[i].tdb.jd)<1e-8
        c=position('G',t[i].mjd)
        expected=np.array(line[2:5],dtype=float)@c.cartesian.xyz.value/299792.458
        measured=(r.bmjd_tdb_G-t[i].tdb.mjd)*86400
        out.append(dict(dataset=r.dataset,horizons_s=expected,header_s=measured,difference_s=measured-expected))
    data=dict(url=response.url,sha256=hashlib.sha256(doc.encode()).hexdigest(),checks=out)
    (ROOT/'evidence/m13_horizons_check.json').write_text(json.dumps(data,indent=2)+'\n')
    print(pd.DataFrame(out).to_string(index=False))


if __name__=='__main__':main()
