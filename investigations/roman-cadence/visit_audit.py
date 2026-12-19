"""Compare archive visit IDs with the STScI list and audit pointing via WFI11 headers."""
import io
import threading
import asdf
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
from catalogues import *

LIST="https://roman-docs.stsci.edu/files/278176941/278176948/1/1796739031571/visits_M.csv"
CACHE=C/"headers"
LOCAL=threading.local()


def fetch(key,program=1018):
    root=CACHE if int(program)==1018 else C/"additional_headers"
    path=root/(key+".yaml")
    if not path.exists():
        if not hasattr(LOCAL,"session"):
            LOCAL.session=requests.Session()
            LOCAL.session.mount("https://",HTTPAdapter(max_retries=Retry(
                total=5,backoff_factor=1,status_forcelist=[429,500,502,503,504])))
        url=f"https://stpubdata.s3.us-east-1.amazonaws.com/roman/public/{program}/L2/{key}_cal.asdf"
        buf=b""
        while b"\n...\n" not in buf:
            start=len(buf)
            assert start<2097152
            r=LOCAL.session.get(url,headers={"Range":f"bytes={start}-{start+131071}"},timeout=90)
            r.raise_for_status()
            assert r.status_code==206 and r.headers["Content-Range"].startswith(f"bytes {start}-")
            buf+=r.content
        path.write_bytes(buf[:buf.index(b"\n...\n")+5])
    return path.read_bytes()


def table():
    path=C/"visits_M.csv"
    if not path.exists():
        r=requests.get(LIST,timeout=90)
        r.raise_for_status()
        path.write_bytes(r.content)
    x=visits()
    k=pd.read_csv(path,dtype={"visit_id":str})
    assert len(k)==795 and k.visit_id.is_unique
    x["visit_id"]=x.fileSetName.str[1:20]
    assert x.groupby("visit_id").size().eq(18).all()
    x=x[x.sca==11].copy()
    v=x.merge(k,on="visit_id",how="outer",validate="one_to_one",indicator=True)
    assert not (v._merge=="right_only").any()
    v["listed"]=v._merge=="both"
    t=pd.to_datetime(v.exposure_start_time,format="ISO8601",utc=True)
    other=pd.to_datetime(v.start_utc,format="mixed",utc=True)
    assert t.is_unique and (t[v.listed]==other[v.listed]).all()
    print("STScI list SHA256",sha256(path.read_bytes()).hexdigest())
    print(pd.crosstab(v.date,v.listed),flush=True)
    return v.sort_values(["date","step"])


def run():
    CACHE.mkdir(parents=True,exist_ok=True)
    v=table()
    result=[]
    with ThreadPoolExecutor(4) as pool:
        for row,buf in zip(v.itertuples(),pool.map(fetch,v.fileSetName)):
            with asdf.open(io.BytesIO(buf),lazy_load=True,memmap=False,lazy_tree=True) as f:
                m=f["roman"]["meta"]
                exp=m["exposure"]
                info=dict(date=row.date,step=row.step,name=row.fileSetName,listed=row.listed,
                          header=sha256(buf).hexdigest(),start=str(exp["start_time"]),
                          seconds=float(exp["effective_exposure_time"]))
                for k in ("data_problem","engineering_quality","truncated","hga_move"):
                    info[k]=str(exp.get(k))
                for k in ("jitter_major","jitter_minor","jitter_position_angle","jitter_quality"):
                    info[k]=m["guide_star"].get(k)
                result.append(info)
            if len(result)%100==0:
                print("read",len(result),flush=True)
    q=pd.DataFrame(result)
    save(q,"visits")
    print(q.groupby(["date","listed","engineering_quality","data_problem","truncated","hga_move"],
                    dropna=False).size())
    print(q.groupby(["date","listed"]).jitter_major.describe())


if __name__=="__main__":
    run()
