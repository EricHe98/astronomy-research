"""Count possible matches in independent ground archives, no individual epochs."""
from census import SOURCES,get,HERE,VIZ,pd,np,save
from cutouts import read
import io
import re

SKY="https://skymapper.anu.edu.au/sm-cone/public/query"


def eros(a):
    p={"-source":"II/390/xcat","-out.all":"1","-c":f"{a.ra:.10f} {a.dec:.10f}","-c.rs":"6","-out.max":"unlimited"}
    b=get("eros_meta_"+a.source_id+".tsv",VIZ,p).decode("latin1")
    assert "#Name: II/390/xcat" in b
    fields=[k.split("\t")[1] for k in b.splitlines() if k.startswith("#Column")]
    rows=[dict(zip(fields,[l.strip() for l in k.split("\t")],strict=True))
          for k in b.splitlines() if re.match(r"^ *\d+\.\d+\t",k)]
    return sorted(rows,key=lambda s:float(s["_r"]))


def sky(a):
    p=dict(RA=f"{a.ra:.10f}",DEC=f"{a.dec:.10f}",SR=6/3600,VERB=3,RESPONSEFORMAT="CSV")
    b=get("smss_meta_"+a.source_id+".csv",SKY,p)
    t=pd.read_csv(io.BytesIO(b),dtype={"object_id":str}).copy()
    t["offset"]=3600*np.hypot((t.raj2000-a.ra)*np.cos(np.radians(a.dec)),t.dej2000-a.dec)
    assert t.offset.lt(6.1).all()
    return t.sort_values("offset")


def main():
    x=read("candidates").query("flag")
    e,s=[],[]
    for a in x.itertuples():
        r=eros(a)
        t=sky(a)
        key=dict(ogle=a.ogle,source_id=a.source_id)
        for row in r or [{}]:
            e.append(dict(**key,matches=len(r),**row))
        cols=["object_id","smss_j","raj2000","dej2000","offset","flags","ngood","nimaflags","mean_fwhm"]
        cols+=[b+"_ngood" for b in "uvgriz"]
        for row in t[cols].to_dict("records") or [{}]:
            s.append(dict(**key,matches=len(t),**row))
        print(a.ogle,[k["EROS"] for k in r if float(k["_r"])<1],
              t[t.offset.lt(1)].ngood.tolist(),flush=True)
    save(pd.DataFrame(e),"eros_coverage")
    save(pd.DataFrame(s),"skymapper_coverage")
    save(pd.DataFrame(SOURCES),"other_sources")


if __name__=="__main__":
    main()
