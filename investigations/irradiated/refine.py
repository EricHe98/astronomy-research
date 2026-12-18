"""Refine the seven time-only search centres against Gaia and propagate positions."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import io
import numpy as np
import pandas as pd
import requests
from astropy.table import Table
from preflight import C,HERE,VIZ,save


def one(row):
    f=C/(row.key+"-gaia.tsv")
    if not f.exists():
        r=requests.get(VIZ,params={"-source":"I/355/gaiadr3","-c":f"{row.ra:.7f} {row.dec:+.7f}","-c.rs":10,
            "-out":"_r,Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Gmag,BP-RP","-sort":"_r"},timeout=100)
        r.raise_for_status()
        assert "#Column" in r.text
        f.write_bytes(r.content)
    ls=[l for l in f.read_text(encoding="utf8").splitlines() if l and not l.startswith("#")]
    t=pd.read_csv(io.StringIO("\n".join(ls[:1]+ls[3:])),sep="\t",skipinitialspace=True,dtype={"Source":str})
    v=t[abs(t.Gmag-row.g)<.12]
    out=dict(key=row.key,possible=len(v),sha256=sha256("\n".join(ls).encode()).hexdigest())
    if len(v)!=1:
        return out
    g=v.iloc[0]
    h=Table.read(C/(row.key+"-times.tbl"),format="ascii.ipac").to_pandas()
    dt=(h.mjd-57388.5)/365.25
    dx=(h.ra-g.RA_ICRS)*3600*np.cos(np.deg2rad(g.DE_ICRS))-.001*dt*g.pmRA
    dy=(h.dec-g.DE_ICRS)*3600-.001*dt*g.pmDE
    h["offset"]=np.hypot(dx,dy)
    near=h[h.offset<=1.5].sort_values("offset").drop_duplicates(["scan_id","frame_num"]).sort_values("mjd")
    maxshift=(float(g["_r"])+.01*np.hypot(g.pmRA,g.pmDE))
    return dict(**out,source=g.Source,ra=g.RA_ICRS,dec=g.DE_ICRS,pm_ra=g.pmRA,pm_dec=g.pmDE,
        dr3_g=g.Gmag,frames=len(near),epochs=int((near.mjd.diff()>30).sum())+int(len(near)>0),
        median_offset=near.offset.median(),max_10yr_arcsec=maxshift)


if __name__=="__main__":
    t=pd.read_csv(HERE/"sample.csv")
    sample=t[t.clock_screen|(t.detectors>0)]
    with ThreadPoolExecutor(3) as pool:
        z=pd.DataFrame(pool.map(one,sample.itertuples()))
    save(z,"matches")
    print(z.drop(columns="sha256").round(5).to_string(index=False))
