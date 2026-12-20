"""Request NSC DR2 through the official anonymous client. No account required."""
import sys
import time
import io
import re
from hashlib import sha256
from census import pd,np,CACHE,save,SOURCES
from cutouts import read


def query(sql):
    name="nsc_"+sha256(sql.encode()).hexdigest()[:20]+".csv"
    dst=CACHE/name
    if not dst.exists():
        # Optional isolated installation for the NOIRLab client.
        if (CACHE/"noirlab").is_dir():
            sys.path.insert(0,str(CACHE/"noirlab"))
        from dl import queryClient as qc
        from dl.Util import ANON_TOKEN
        for delay in (0,30,75,130,240,360):
            time.sleep(delay)
            try:
                csv=qc.query(token=ANON_TOKEN,sql=sql,fmt="csv",timeout=150)
            except Exception as error:
                reason=str(error).replace(str(ANON_TOKEN),"anonymous")
                print("NSC service",reason[:90],flush=True)
                if re.search("does not exist|syntax error|invalid column|permission denied",reason,re.I):
                    raise ValueError(reason[:300]) from None
                continue
            if "ra,dec" not in csv.splitlines()[0]:
                raise ValueError("Unexpected response from NSC")
            tmp=dst.with_suffix(".part")
            tmp.write_bytes(csv.encode())
            tmp.replace(dst)
            break
    if not dst.is_file():
        raise RuntimeError("NSC service unavailable, retry later")
    raw=dst.read_bytes()
    body=b"\n".join(sorted(raw.splitlines()))
    SOURCES.append(dict(file=name,url="https://datalab.noirlab.edu/query",query=sql,
                        length=len(raw),sha256=sha256(body).hexdigest()))
    return pd.read_csv(io.BytesIO(raw),dtype={"id":str,"objectid":str,"measid":str})


def catalog():
    t=read("season_roster").sort_values("source_id")
    tests=[f"'t'=Q3C_RADIAL_QUERY(ra,dec,{a.ra:.9f},{a.dec:.9f},0.00223)" for a in t.itertuples()]
    sql="SELECT id,ra,dec,ndet FROM nsc_dr2.object WHERE "+" OR ".join(tests)
    allstars=query(sql).sort_values("id")
    assert allstars.id.is_unique
    rows=[]
    for a in t.itertuples():
        sep=np.hypot((allstars.ra-a.ra)*np.cos(np.radians(a.dec)),allstars.dec-a.dec)*3600
        d=allstars.assign(offset=sep).loc[sep.le(8)].sort_values("offset")
        for k,v in enumerate(d.to_dict("records") or [{}]):
            rows.append(dict(ogle=a.ogle,role=a.role,source_id=a.source_id,rank=k,**v))
    result=pd.DataFrame(rows)
    assert result.ogle.nunique()==65
    return result


if __name__=="__main__":
    d=catalog()
    save(d,"nsc_fields")
    save(pd.DataFrame(SOURCES),"nsc_metadata")
    target=d[d["rank"].eq(0)]
    print(target[target.role.ne("control")][["ogle","id","ndet","offset"]].round(3).to_string(index=False))
    print("Within 0.4 arcsec",target.offset.le(.4).sum(),"of 65",target.ndet.sum(),"detections")
