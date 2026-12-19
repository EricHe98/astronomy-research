"""Targeted calibrated Roman pixels for every predeclared image interval."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import argparse
import sys
import time
from inputs import np,pd,read,save,HERE,CACHE,json
from forecast import unit
from acquire import frames, reserve, ARC
from lightcurves import exposure_times
from ground import bands
sys.path.insert(0,str(HERE.parents[1]/"scripts"))
from roman_cutout import RomanImage

SIDE = 49
PIXELS = CACHE/"stamps"


def plan():
    r = read("all_pairs")
    ids = r[r.accepted & r.unnamed][["ogle","id"]]
    ids = ids.merge(read("event_inventory")[["id","ra","dec"]].rename(columns={"ra":"east","dec":"north"}),
                    on="id",validate="one_to_one")
    x = read("forecasts")
    rows = []
    for visit in ("early","late"):
        a = frames(visit)
        sel = x[x.visit.eq(visit)].merge(ids,on="ogle")
        if visit=="late":
            extra = x[x.visit.eq(visit) & x.ogle.isin(["OGLE-LMC-ECL-13272","OGLE-LMC-ECL-13314"])].copy()
            extra["east"],extra["north"],extra["id"] = extra.ra,extra.dec,"context"
            sel = pd.concat([sel,extra],ignore_index=True)
        for s in sel.itertuples():
            det = int(s.id.split()[1][:2]) if visit=="late" and s.id!="context" else s.det
            f = a[a.det.eq(det)].reset_index(drop=True)
            t,vec = exposure_times(f,visit)
            jd = t+2400000.5+(vec@unit(s.ra,s.dec))/86400
            h = (jd-s.primary_hjd)*24
            use = bands(h)
            if s.id=="context":
                labels = np.where(np.arange(len(f))==len(f)//2,3,-1)
            else:
                labels = np.select(use,[0,1,2],-1)
            for j in np.flatnonzero(labels>=0):
                rows.append(dict(ogle=s.ogle,id=s.id,visit=visit,det=det,ra=s.east,dec=s.north,
                                 group=int(labels[j]),step=j,key=f.fileSetName.iloc[j],offset_h=h[j]))
    q = pd.DataFrame(rows)
    assert len(q)==355 and (q.group<3).sum()==353
    assert reserve().query(unit(q.ra,q.dec))[0].min()*ARC>8
    return q.sort_values(["visit","ogle","step"])


def path(a):
    return PIXELS/(a.ogle+"-"+a.key+".npz")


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
    print(q.groupby(["visit","ogle"]).size(),flush=True)
    begin = time.monotonic()
    todo = [r for r in q.itertuples() if not path(r).exists()]
    with ThreadPoolExecutor(workers) as pool:
        for i,_ in enumerate(pool.map(stamp,todo),1):
            if i==1 or i%25==0:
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
