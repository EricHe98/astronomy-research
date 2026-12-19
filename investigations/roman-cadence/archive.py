"""Read OGLE's public archive without extracting arbitrary paths. Roman remains held out."""
import io
import tarfile
import time
from windows import *

OPT=C/"ogle-photometry"


def sample():
    t=read("targets")
    return t[t.early+t.late>0].copy()


def obtain():
    f=C/"dsct-phot.tar.gz"
    if not f.exists():
        for j in range(3):
            try:
                r=requests.get(DURL+"phot.tar.gz",timeout=(20,200))
                r.raise_for_status()
                if not r.content.startswith(b"\x1f\x8b"):
                    raise ValueError("unrecognized OGLE bundle")
                f.write_bytes(r.content)
                break
            except (requests.RequestException,ValueError):
                if j==2:
                    raise
                time.sleep(8)
    digest=sha256(f.read_bytes()).hexdigest()
    wanted=set(sample().id)
    records=[]
    OPT.mkdir(parents=True,exist_ok=True)
    with tarfile.open(f,"r|gz") as stream:
        for member in stream:
            path=Path(member.name)
            if not member.isfile() or path.parent.name not in ("I","V") or path.stem not in wanted:
                continue
            assert path.suffix==".dat" and member.size<4000000
            raw=stream.extractfile(member).read()
            assert len(raw)==member.size
            (OPT/(path.parent.name+"-"+path.name)).write_bytes(raw)
            records.append(dict(id=path.stem,band=path.parent.name,file=member.name,n=len(raw.splitlines()),
                                sha256=sha256(raw).hexdigest()))
    print("Bundle",digest,len(records))
    assert records
    # No OGLE-IV I light curve exists for this object. Its old field ID is LMC103.2.95181.
    missing=wanted-{v["id"] for v in records if v["band"]=="I"}
    assert missing=={"OGLE-LMC-DSCT-01386"}
    url=DURL.replace("ogle4/OCVS","ogle3/OIII-CVS")+"phot/I/OGLE-LMC-DSCT-1386.dat"
    fallback=C/"old-1386.dat"
    if not fallback.exists():
        r=requests.get(url,timeout=60)
        r.raise_for_status()
        fallback.write_bytes(r.content)
    raw=fallback.read_bytes()
    assert len(raw.splitlines())==936
    (OPT/"I-OGLE-LMC-DSCT-01386.dat").write_bytes(raw)
    records.append(dict(id="OGLE-LMC-DSCT-01386",band="I",file=url,n=936,sha256=sha256(raw).hexdigest()))
    v=pd.DataFrame(records).sort_values(["id","band"])
    assert set(v[v.band=="I"].id)==wanted and not v.duplicated(["id","band"]).any()
    save(v,"optical_files")
    (HERE/"optical_bundle.sha256").write_text(digest+"  phot.tar.gz\n")
    print(v.groupby("band").n.agg(["size","sum","min","median","max"]))


def series(k,band="I"):
    return np.loadtxt(OPT/(band+"-"+k+".dat"),ndmin=2).T


if __name__=="__main__":
    obtain()
