"""Cache original OGLE-III/IV series by unique survey identity. Never unpack member paths."""
from hashlib import sha256
from pathlib import PurePosixPath
import tarfile
import time
import requests
from census import CACHE,pd,save,OCVS
from precursor import PRE
from epochs import read
from orbits import check_frozen

OPT=CACHE/"optical"
SIZES={("iii","lmc"):105678781,("iii","smc"):40760554,("iv","lmc"):1069362444,("iv","smc"):156414869}


def fetch(tag,area):
    url=(PRE if tag=="iii" else OCVS)+area+"/ecl/phot.tar.gz"
    dest=OPT/(tag+"_"+area+".tar.gz")
    tmp=dest.with_suffix(".part")
    size=SIZES[tag,area]
    for j in range(6):
        if dest.exists():
            assert dest.stat().st_size==size
            break
        n=tmp.stat().st_size if tmp.exists() else 0
        if n==size:
            tmp.replace(dest)
            break
        assert 0<=n<size
        try:
            with requests.get(url,headers={"Range":f"bytes={n}-{size-1}"},stream=True,timeout=(20,150)) as r:
                r.raise_for_status()
                assert r.status_code==206 and r.headers["Content-Range"]==f"bytes {n}-{size-1}/{size}"
                with tmp.open("ab") as f:
                    for b in r.iter_content(256*1024):
                        f.write(b)
            if tmp.stat().st_size!=size:
                raise IOError("Incomplete ground archive")
            tmp.replace(dest)
            break
        except (requests.RequestException,IOError):
            if j==5:
                raise
            time.sleep(2**j)
    assert dest.is_file()
    h=sha256()
    with dest.open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""):
            h.update(b)
    return dest,dict(release=tag,area=area,url=url,size=size,sha256=h.hexdigest())


def lookup(tag,band,star):
    return OPT/tag/band/(star+".dat")


def collect(tag,area):
    x=read("precursor")
    x=x[x.area.eq(area)]
    if tag=="iii":
        x=x[x.matched]
    key="iii" if tag=="iii" else "ogle"
    names=x.set_index(key).source_id.to_dict()
    assert len(names)==len(x)
    for band in ["I","V"]:
        (OPT/tag/band).mkdir(parents=True,exist_ok=True)
    print("retrieving",tag,area,len(x),flush=True)
    f,rec=fetch(tag,area)
    got={}
    with tarfile.open(f,mode="r|gz",bufsize=1024*1024) as z:
        for member in z:
            name=PurePosixPath(member.name)
            if not member.isfile() or name.suffix!=".dat" or name.stem not in names:
                continue
            band=name.parent.name
            if band not in ("I","V"):
                continue
            assert (name.stem,band) not in got and 0<=member.size<10_000_000
            data=z.extractfile(member).read()
            assert len(data)==member.size
            out=lookup(tag,band,name.stem)
            out.write_bytes(data)
            got[name.stem,band]=dict(bytes=len(data),sha256=sha256(data).hexdigest())
    rows=[]
    for star,source in sorted(names.items()):
        for band in ("I","V"):
            found=got.get((star,band),{})
            rows.append(dict(source_id=source,area=area,release=tag,star=star,band=band,
                             available=bool(found),**found))
    print("members",tag,area,len(got),len(rows),flush=True)
    assert got
    return rec,rows


def main():
    check_frozen()
    OPT.mkdir(parents=True,exist_ok=True)
    records=[]
    rows=[]
    for tag in ("iii","iv"):
        for area in ("smc","lmc"):
            rec,v=collect(tag,area)
            records.append(rec)
            rows.extend(v)
    save(pd.DataFrame(records),"optical_archives")
    d=pd.DataFrame(rows)
    assert len(d)==2*(5421+1482) and not d.duplicated(["release","source_id","band"]).any()
    save(d,"optical_files")
    print(d.groupby(["release","area","band"]).available.sum())


if __name__=="__main__":
    main()
