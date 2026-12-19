"""Three reference images per detector, including all optical controls."""
from concurrent.futures import ThreadPoolExecutor
import acquire
from acquire import manifest,fs,unit,cKDTree,reserve,retrieve,dest
from footprints import sky_at
from catalogues import np,pd,read,save,CACHE

AXIS=CACHE/"axes"
STEPS=(108,324,540)


def roster():
    f=read("field")
    g=read("targets").merge(f[["source_id","pmra","pmdec"]],on="source_id",validate="one_to_one")
    v=sky_at(g,2026.91)
    g["ra_now"]=np.degrees(np.arctan2(v[:,1],v[:,0]))%360
    g["dec_now"]=np.degrees(np.arcsin(v[:,2]))
    assert len(g)==294
    return g


def frames():
    m=manifest("late")
    z=m[m.step.isin(STEPS)]
    assert len(z)==54
    return z


def main():
    AXIS.mkdir(exist_ok=True,parents=True)
    acquire.ROOT=AXIS
    g=roster()
    s3=fs.S3FileSystem(anonymous=True,region="us-east-1",connect_timeout=30,request_timeout=100)
    avoid=reserve()
    trees={d:cKDTree(unit(q.ra_now,q.dec_now)) for d,q in g.groupby("late_det")}
    def one(a):
        if not dest(a.key).exists():
            retrieve(a.key,trees[a.det],avoid,s3,a.columns_sha256)
        with np.load(dest(a.key)) as z:
            assert int(z["n"])==a.sources and str(z["digest"])==a.columns_sha256
            return dict(det=a.det,step=a.step,key=a.key,sources=a.sources,kept=len(z["row"]),
                        columns_sha256=a.columns_sha256)
    out=[]
    with ThreadPoolExecutor(3) as pool:
        for record in pool.map(one,frames().itertuples()):
            out.append(record)
            if len(out)%9==0:
                print(len(out),"of 54",flush=True)
    save(pd.DataFrame(out),"axis_inputs")


if __name__=="__main__":
    main()
