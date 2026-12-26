"""Source identities, neighbours and optical coverage before fitting any light curves."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from types import SimpleNamespace
import io
import numpy as np
import pandas as pd
from metadata import FIELDS,VIZ,C,HERE,get,save
from ztf_inventory import match


def identify(row):
    k,ra,dec=row
    result=dict(KIC=k)
    source,fields=FIELDS["gaia"]
    f=C/f"survey-{k}.tsv"
    text=get(VIZ,{"-source":source,"-c":f"{ra:.7f} {dec:+.7f}","-c.rs":"20","-out.max":2000,
                  "-out":fields,"-sort":"_r"},f,"#Table")
    lines=[v for v in text.splitlines() if v.strip() and not v.startswith("#")]
    result["sha"]=sha256("\n".join(lines).encode()).hexdigest()
    if len(lines)<4:
        return result
    g=pd.read_csv(io.StringIO("\n".join(lines[:1]+lines[3:])),sep="\t",skipinitialspace=True,dtype={"Source":str})
    a=g.iloc[0]
    result.update(a.to_dict())
    other=g[g.Source!=a.Source]
    result["next"]=other._r.min()
    for r in (2,6,12):
        v=other[other._r<r]
        result["other"+str(r)]=np.sum(10**(-.4*(v.Gmag-a.Gmag)))
    return result


def main():
    t=pd.read_csv(HERE/"priors.csv")
    t=t[t.group.isin(["similar","intermediate","unequal"])]
    u=pd.read_csv(HERE/"coverage.csv")
    b=pd.read_csv(HERE/"metadata.csv")
    r=u[u.KIC.isin(b.KIC)&~u.KIC.isin(t.KIC)]
    a=t[["KIC","_RA","_DE"]].values.tolist()+r[["KIC","ra","dec"]].values.tolist()
    with ThreadPoolExecutor(3) as pool:
        g=pd.DataFrame(pool.map(identify,[(int(k),ra,dec) for k,ra,dec in a])).sort_values("KIC")
    g["correct"]=g._r<1.5
    save(g,"sources")
    print(len(g),g.correct.sum(),flush=True)
    with ThreadPoolExecutor(3) as pool:
        objs=[SimpleNamespace(KIC=i.KIC,gaia_RA_ICRS=i.RA_ICRS,gaia_DE_ICRS=i.DE_ICRS) for i in g[g.correct].itertuples()]
        z=pd.concat(pool.map(match,objs),ignore_index=True).sort_values(["KIC","oid"])
    save(z[z.matched],"objects")
    print(z[z.matched].groupby(["KIC","filtercode"]).ngoodobs.sum().unstack().describe().round(1))


if __name__=="__main__":
    main()
