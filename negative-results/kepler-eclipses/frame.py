"""Freeze the catalogue frame before any epoch photometry. Use the local overview cache."""
from pathlib import Path
from hashlib import sha256
import io
import json
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from metadata import get,save
from preflight import HERE,CACHE,VIZ,catalogue
from villanova import record


def unpack(v):
    lines=[l for l in v.splitlines()[1:] if l.strip() and not l.startswith("#")]
    return pd.read_csv(io.StringIO("\n".join([lines[0]]+lines[3:])),sep="\t",skipinitialspace=True)


def parent():
    f=CACHE/"kobulnicky.tsv"
    s=get(VIZ,{"-source":"J/ApJS/262/12","-out.max":10000,"-out.all":1},f,"#Table")
    t,d=[unpack(x) for x in s.split("#Table")[1:]]
    assert t.KIC.nunique()==len(t)==783 and len(d)==114
    k,_=catalogue()
    match=k.merge(t[["KIC","Per"]],on="KIC",suffixes=("k",""))
    m=match.assign(delta=abs(match.Perk-match.Per)).sort_values("delta").drop_duplicates("KIC")
    t=t.merge(m[["KIC","Kpmag","delta"]],on="KIC",how="left")
    t=t.merge(d[["KIC","i","T2/T1","T2/T1-16","T2/T1-84","RMS"]],how="left",on="KIC",suffixes=("","_det"))
    t["status"]=np.select([~t.Per.between(.2,.65),t.i<80,t.Kpmag.isna(),~t.Kpmag.between(12.7,15.6)],
                          ["period","inclination","no_Kp","brightness"],default="selected")
    t=t.sort_values("KIC").reset_index(drop=True)
    save(t[["KIC","Per","i","Flag","Kpmag","delta","status"]],"frame")
    (HERE/"model.sha256").write_text(sha256("\n".join(l for l in s.splitlines() if not l.startswith("#")).encode()).hexdigest()+"\n")
    return t[t.status=="selected"]


def main():
    t=parent()
    print(t.groupby("Flag").size(),flush=True)
    with ThreadPoolExecutor(2) as pool:
        z=pd.DataFrame([i for a in pool.map(record,t.KIC) for i in a])
    if "error" in z:
        raise RuntimeError(z[z.error.notna()].KIC.to_list())
    z=z[z.in_catalog].merge(t,on="KIC")
    z=z.assign(diff=abs(z.per-z.Per)).sort_values("diff").drop_duplicates("KIC").sort_values("KIC")
    assert len(z)==len(t)
    z["A"]=(z.pdepth-z.sdepth)/(z.pdepth+z.sdepth)
    z["group"]=np.select([z["diff"]>.0001,~z.sep.between(.47,.53),~(z.pdepth>.15),~(z.sdepth>.05),
        abs(z.A)>=.15,abs(z.A)<=.06],["period","separation","primary","secondary","unequal","similar"],default="intermediate")
    out=z.drop(columns=["K16","Simbad","recno","D","status","cosi-16","cosi-50","cosi-84"])
    save(out,"priors")
    print(pd.crosstab(z.group,z.Flag))
    print(z.groupby("group")[["pdepth","sdepth","A","RMS"]].median().round(4))


if __name__=="__main__":
    main()
