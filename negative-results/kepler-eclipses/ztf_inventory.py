"""Public DR24 object summary and agency coordinates only, no light curves."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import io
import numpy as np
import pandas as pd
from metadata import HERE,C,get,save

TAP="https://irsa.ipac.caltech.edu/TAP/sync"


def match(row):
    path=C/f"{row.KIC}-ztf.csv"
    ra,dec=row.gaia_RA_ICRS,row.gaia_DE_ICRS
    sql=("SELECT oid,ra,dec,field,ccdid,qid,fid,filtercode,ngoodobs,nobs,refmag,medmagerr "
         "FROM ztf_objects_dr24 WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
         f"CIRCLE('ICRS',{ra:.9f},{dec:.9f},0.0033333333))")
    s=get(TAP,dict(LANG="ADQL",REQUEST="doQuery",FORMAT="csv",QUERY=sql),path,"ngoodobs")
    d=pd.read_csv(io.StringIO(s),dtype={"oid":str})
    d["KIC"]=row.KIC
    d["separation"]=3600*np.hypot((d.ra-ra)*np.cos(np.deg2rad(dec)),d.dec-dec)
    d["matched"]=d.separation<1.5
    d["sha256"]=sha256("\n".join(sorted(s.splitlines())).encode()).hexdigest()
    return d


def main():
    d=pd.read_csv(HERE/"metadata.csv")
    with ThreadPoolExecutor(3) as pool:
        t=pd.concat(pool.map(match,d.itertuples()),ignore_index=True).sort_values(["KIC","oid"])
    save(t,"ztf_inventory")
    print(t[t.matched].groupby(["KIC","filtercode"]).agg({"ngoodobs":"sum","oid":"count","medmagerr":"median","refmag":"median"}).round(4))


if __name__=="__main__":
    main()
