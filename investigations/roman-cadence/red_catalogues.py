"""Collect all F087 catalogues and their header times at the four fixed positions."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from additional_clock import measure,fetch
from additional_windows import inventory
from catalogues import acquire,fs,cKDTree
from windows import read,unit,save,C,pd
from counterpart_images import FOUR


def run(workers):
    x=inventory()
    q=x[x.optical_element.eq("F087")].copy()
    q["date"]=q.exposure_start_time.str[:10]
    cols=["id","program","sca","date","fileSetName","exposure_start_time","productLevel","edge","eligible"]
    save(q[cols],"red_frames")
    sub=q[q.eligible]
    assert sub.fileSetName.nunique()==len(sub)==244 and set(sub.id)==set(FOUR)
    p=read("targets").set_index("id").loc[FOUR]
    sky=cKDTree(unit(p.ra,p.dec))
    g=read("guide").set_index("id")
    for name in ("additional_headers","red_patches"):
        (C/name).mkdir(exist_ok=True)
    s3=fs.S3FileSystem(anonymous=True,region="us-east-1")
    def collect(r):
        buf=fetch(r.fileSetName,r.program)
        acquire(r,sky,s3)
        return buf
    times=[]
    with ThreadPoolExecutor(workers) as pool:
        for a,buf in zip(sub.itertuples(),pool.map(collect,sub.itertuples())):
            times.append(measure(a,buf,g.loc[a.id]))
            if len(times)%40==0:
                print(len(times),flush=True)
    out=pd.DataFrame(times).sort_values(["id","hjd"])
    save(out,"red_times")
    print(out.groupby(["program","clock"]).duration.agg(["size","min","max"]))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=4)
    run(parser.parse_args().workers)
