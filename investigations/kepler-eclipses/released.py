"""Reconcile the archive's released counts for every OID, including all-flagged curves."""
from hashlib import sha256
import io
import pandas as pd
from basics import C,read,save
from metadata import get
from ztf_inventory import TAP


def main():
    ids=read("objects")[["KIC","oid","nobs","ngoodobs"]].sort_values("oid")
    groups=[]
    for i in range(0,len(ids),60):
        sub=ids.oid.iloc[i:i+60].to_list()
        sql="SELECT oid,nobsrel,ngoodobsrel FROM ztf_objects_dr24 WHERE oid IN ("+",".join(sub)+")"
        key=sha256(sql.encode()).hexdigest()[:16]
        f=C/f"released-{key}.csv"
        s=get(TAP,dict(LANG="ADQL",REQUEST="doQuery",FORMAT="csv",QUERY=sql),f,"ngoodobsrel")
        t=pd.read_csv(io.StringIO(s),dtype={"oid":str})
        assert sorted(t.oid)==sub
        t["digest"]=sha256("\n".join(sorted(s.splitlines())).encode()).hexdigest()
        groups.append(t)
    u=ids.merge(pd.concat(groups),on="oid",validate="one_to_one")
    w=read("ztf_download").dropna(subset=["oid"])
    a=u.merge(w[["KIC","oid","n","clear"]],on=["KIC","oid"],how="outer",indicator=True)
    save(a,"released")
    print(a[["nobs","nobsrel","n","ngoodobs","ngoodobsrel","clear"]].sum())
    print("unmatched",sum(a._merge!="both"),"epoch mismatch",sum(a.n!=a.nobsrel),"flag mismatch",sum(a.clear!=a.ngoodobsrel))


if __name__=="__main__":
    main()
