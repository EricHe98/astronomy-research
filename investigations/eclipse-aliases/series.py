"""Cache all primary and independent series. No transit or image files enter git.

Archive reader and Gaia DataLink request adapted from e9a8763.
"""
import io
from hashlib import sha256
from pathlib import PurePosixPath
import tarfile
import time
import requests
from census import CACHE,pd,save,OCVS,VIZ,SOURCES,get
from cutouts import read

OPT=CACHE/"optical"
SIZES={("iv","lmc"):1069362444,("iv","smc"):156414869}
SHA={"lmc":"e2ced2bd0428978fb440c84c8bdfa5944ba51e194b550f29817d740833015735",
     "smc":"3cd9478f5fb9b70d9fdd687a8c589cebb83ba45506cad74f3f28741f0a26c3bd"}
SERVER="https://gea.esac.esa.int/data-server/data"
SMSS="https://api.skymapper.nci.org.au/public/tap/sync"


def fetch(tag,area):
    url=OCVS+area+"/ecl/phot.tar.gz"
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
    assert h.hexdigest()==SHA[area]
    return dest,dict(release=tag,area=area,url=url,size=size,sha256=h.hexdigest())


def lookup(tag,band,star):
    return OPT/tag/band/(star+".dat")


def collect(tag,area):
    x=read("season_roster")
    x=x[x.area.eq(area)]
    key="ogle"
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


def gaia(ids):
    args=dict(RETRIEVAL_TYPE="EPOCH_PHOTOMETRY",ID=",".join(ids),RELEASE="Gaia DR4",
              DATA_STRUCTURE="DATAMODEL_GAIA",FORMAT="csv",VALID_DATA="false")
    key="gaia_"+sha256(args["ID"].encode()).hexdigest()[:18]+".csv"
    f=CACHE/key
    if not f.exists():
        for j in range(5):
            try:
                r=requests.post(SERVER,data=args,timeout=(25,340))
                r.raise_for_status()
                assert r.content.startswith(b"solution_id,source_id,transit_id,")
                tmp=f.with_suffix(".part")
                tmp.write_bytes(r.content)
                tmp.replace(f)
                break
            except (requests.RequestException,AssertionError):
                if j==4:
                    raise
                time.sleep(4*(j+1))
    b=f.read_bytes()
    t=pd.read_csv(io.BytesIO(b),dtype={"source_id":str,"transit_id":str})
    assert set(t.source_id)==set(ids) and not t.duplicated(["source_id","transit_id"]).any()
    clean=b"\n".join(sorted(b.splitlines()))
    SOURCES.append(dict(file=key,url=SERVER,query=requests.Request("POST",SERVER,data=args).prepare().body,
                        length=len(b),sha256=sha256(clean).hexdigest()))
    return t


def additional():
    x=read("eros_coverage")
    for name in x.loc[x._r.le(1),"EROS"]:
        raw=get("eros_"+name+".tsv",VIZ,{"-source":"II/390/xtime","-out":"EROS,HJD,Rmag,e_Rmag,Bmag,e_Bmag",
                                        "EROS":name,"-out.max":"unlimited"})
        print(name,len(raw),flush=True)
        assert name.encode() in raw and b"#Column" in raw
    q=read("skymapper_coverage")
    keys=sorted(q.loc[q.offset.lt(.4)&q.ngood.ge(20),"object_id"].astype(int).astype(str))
    assert keys==["490858287","490866119"]
    sql=("SELECT p.object_id,p.image_id,p.filter,p.mag_psf,p.e_mag_psf,p.flags,p.nimaflags,"
         "i.date,i.exp_time,i.night_mjd FROM dr4.photometry AS p JOIN dr4.images AS i "
         "ON p.image_id=i.image_id WHERE p.object_id IN ("+",".join(keys)+") ORDER BY p.object_id,p.image_id")
    b=get("smss_epochs.csv",SMSS,dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=sql))
    series=pd.read_csv(io.BytesIO(b),dtype={"object_id":str})
    assert set(series.object_id)==set(keys)
    print("SkyMapper",len(series),flush=True)


def main():
    OPT.mkdir(exist_ok=True,parents=True)
    ids=sorted(read("season_roster").source_id)
    records=[]
    rows=[]
    for area in ["smc","lmc"]:
        f,r=collect("iv",area)
        records.append(f)
        rows.extend(r)
    save(pd.DataFrame(records),"optical_archives")
    save(pd.DataFrame(rows),"optical_files")
    # Balanced 13-star batches include all rejections for an explicit accounting.
    for i in range(0,len(ids),13):
        batch=gaia(ids[i:i+13])
        print(i,len(batch),flush=True)
    additional()
    save(pd.DataFrame(SOURCES),"series_sources")


if __name__=="__main__":
    main()
