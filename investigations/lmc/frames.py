"""Cache only the two named targets and their common reference field from PID 1018."""
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import sys
import numpy as np
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from coverage import CACHE, HERE, read, unit
from optical import sample, coord, save

sys.path.insert(0,str(HERE.parents[1]/"scripts"))
from roman_cutout import RomanImage

FIELD = ("OGLE-LMC-ECL-31706","OGLE-LMC-ECL-12694")
TARGET = np.array([coord(next(z for z in sample() if z["id"]==name)) for name in FIELD])
CENTER = TARGET.mean(axis=0)
SIDE = 201
FIRST = [0,12,24,36,48,60,72,84,96,108,120,132,144,156,168,180,187,192,196,200,203,206,209,211,213,215]
STORE = CACHE/"pair"


def frame(task):
    ix,key = task
    path = STORE/(key+".npz")
    if path.exists():
        with np.load(path) as f:
            return json.loads(str(f["record"]))
    image = RomanImage(key,int(key[1:6]))
    try:
        wcs = image.meta["wcs"]
        x,y = wcs.invert(*CENTER,with_bounding_box=False)
        x0,y0 = int(round(x))-SIDE//2,int(round(y))-SIDE//2
        r,d = wcs(np.array([x,x+1,x]),np.array([y,y,y+1]))
        jac = 3600*np.array([(r[1:]-r[0])*np.cos(np.deg2rad(CENTER[1])),d[1:]-d[0]])
        xy = np.column_stack(wcs.invert(TARGET[:,0],TARGET[:,1],with_bounding_box=False))-[x0,y0]
        exp = image.meta["exposure"]
        t0,t1 = [Time(str(exp[k]),scale="utc") for k in ["start_time","end_time"]]
        mid = t0+(t1-t0)/2
        eph = image.meta["ephemeris"]
        if str(eph["ephemeris_reference_frame"])!="ICRS/BCRS":
            raise ValueError("Unexpected ephemeris")
        xyz = np.array([eph["spatial_"+c] for c in "xyz"])
        vel = np.array([eph["velocity_"+c] for c in "xyz"])
        dt = (mid.mjd-float(eph["time"]))*86400
        if abs(dt)>300 or not 1.4e8<np.linalg.norm(xyz)<1.6e8:
            raise ValueError("Check spacecraft position and time")
        sun = get_body_barycentric("sun",mid).xyz.to_value("km")
        correction = unit(TARGET)@(xyz+vel*dt-sun)/299792.458
        stamps = {name:image.patch(name,x0,y0,SIDE) for name in ("data","dq","err")}
        record = dict(index=ix,dataset=key,utc=str(mid),hjd=(mid.jd+correction/86400).tolist(),
                      jac=jac.tolist(),origin=[x0,y0],xy=xy.tolist(),version=image.version,etag=image.etag,
                      header_sha256=image.header_hash,transfer=image.transferred,
                      sha256={k:hashlib.sha256(v.tobytes()).hexdigest() for k,v in stamps.items()})
        np.savez_compressed(path,record=json.dumps(record),**stamps)
        return record
    finally:
        image.close()


def download(stage,indices,detector):
    visits = list(csv.DictReader(read("visits_M.csv")))
    STORE.mkdir(exist_ok=True,parents=True)
    jobs = [(i,"r"+visits[i]["visit_id"]+f"_0001_wfi{detector:02d}_f146") for i in indices]
    with ThreadPoolExecutor(4) as pool:
        records = []
        for r in pool.map(frame,jobs):
            print(r["index"],r["dataset"],r["utc"],flush=True)
            records.append(r)
    save(f"frames_{stage}.json",records)


def load(stage):
    for record in json.loads((HERE/f"frames_{stage}.json").read_text()):
        with np.load(STORE/(record["dataset"]+".npz")) as f:
            planes = [f[k] for k in ("data","dq","err")]
        for k,v in zip(("data","dq","err"),planes):
            if hashlib.sha256(v.tobytes()).hexdigest()!=record["sha256"][k]:
                raise IOError("Cached patch changed")
        yield record,*planes


if __name__=="__main__":
    assert max(FIRST)<216
    download("early",FIRST,15)
