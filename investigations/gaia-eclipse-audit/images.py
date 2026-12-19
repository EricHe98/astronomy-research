"""Illustration only. Acquire one registered sky view of each featured system."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import sys
import argparse
import time
import json
from catalogues import pd,np,CACHE,HERE,save,read
from acquire import reserve,unit,ARC,manifest
sys.path.insert(0,str(HERE.parents[1]/"scripts"))
from roman_cutout import RomanImage

SIDE=49
PIXELS=CACHE/"images"
FEATURES={
    "4658165604849792384":"median retained fraction",
    "4658176187589367680":"middle short-period control by retained fraction",
    "4657979787352941312":"largest opposite coefficient change",
    "4657953055443733760":"only primary G width concern",
    "4658171823884493184":"largest G upper sensitivity",
    "4657976871104540288":"median direction correlation in extension",
    "4658174886246428544":"strongest positive direction correlation",
    "4658271295336846080":"strongest negative direction correlation",
    "4658174366515807360":"known orbital and direction signals"}


def plan():
    from axis_frames import roster
    q=roster()[["source_id","ra_now","dec_now","late_det"]].rename(
        columns={"ra_now":"ra","dec_now":"dec"})
    q=q[q.source_id.isin(FEATURES)].copy()
    q["reason"]=q.source_id.map(FEATURES)
    control=read("positions").query("name=='OGLE-LMC-ECL-47782'").copy()
    control["source_id"]=control.name
    control["reason"]="known binary with weak long visit and strong earlier variability"
    assert len(control)==1
    q=pd.concat([q,control[q.columns]],ignore_index=True)
    m=manifest("late").query("step==324")[["det","key","mjd"]]
    q=q.merge(m,left_on="late_det",right_on="det",validate="many_to_one")
    assert len(q)==len(FEATURES)+1 and reserve().query(unit(q.ra,q.dec))[0].min()*ARC>8
    return q[["source_id","reason","ra","dec","det","key","mjd"]]


def path(a):
    return PIXELS/(a.source_id+"-"+a.key+".npz")


def stamp(a):
    out = path(a)
    if out.is_file():
        return
    im = RomanImage(a.key,program=1018)
    try:
        wcs = im.meta["wcs"]
        x,y = wcs.invert(a.ra,a.dec,with_bounding_box=False)
        ny,nx = im.planes["data"][2:]
        x0 = int(np.clip(round(x)-SIDE//2,0,nx-SIDE))
        y0 = int(np.clip(round(y)-SIDE//2,0,ny-SIDE))
        r,d = wcs(np.array([x,x+1,x]),np.array([y,y,y+1]))
        jac = 3600*np.array([(r[1:]-r[0])*np.cos(np.deg2rad(a.dec)),d[1:]-d[0]])
        parts = {k:im.patch(k,x0,y0,SIDE) for k in ["data","dq","err"]}
        meta = dict(x=x-x0,y=y-y0,x0=x0,y0=y0,jac=jac.tolist(),etag=im.etag,
                    version=im.version,header=im.header_hash,transferred=im.transferred,
                    sha256=sha256(b"".join(v.tobytes() for v in parts.values())).hexdigest())
        temp = out.with_suffix(".part")
        with temp.open("wb") as f:
            np.savez(f,meta=json.dumps(meta),**parts)
        temp.replace(out)
    finally:
        im.close()


def run(workers):
    PIXELS.mkdir(exist_ok=True,parents=True)
    q = plan()
    print(len(q),"fields",flush=True)
    begin = time.monotonic()
    todo = [r for r in q.itertuples() if not path(r).exists()]
    with ThreadPoolExecutor(workers) as pool:
        for i,_ in enumerate(pool.map(stamp,todo),1):
            if i==1 or i%3==0:
                print(i,len(todo),round(time.monotonic()-begin,1),flush=True)
    records = []
    for a in q.itertuples():
        with np.load(path(a)) as z:
            m = json.loads(str(z["meta"]))
            assert m["sha256"]==sha256(b"".join(z[k].tobytes() for k in ["data","dq","err"])).hexdigest()
            records.append(m)
    v = pd.concat([q.reset_index(drop=True),pd.DataFrame(records)],axis=1)
    save(v,"image_inventory")
    print(len(v),v.transferred.sum())


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=3)
    run(p.parse_args().workers)
