"""Match OGLE double eclipsing variables to Roman Dataset M before measuring flux."""
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path

from astroquery.mast import MastMissions
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
import numpy as np
import requests
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
CACHE = HERE.parents[1]/"data/cache/lmc"
VISITS = "https://roman-docs.stsci.edu/files/278176851/278176858/1/1796739026355/visits_M.csv"
OGLE = "https://www.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/ecl/"
COLS = ["detector","program","optical_element","exposure_type","productLevel","exposure_start_time"]


def read(name):
    p = CACHE/name
    if not p.exists():
        resp = requests.get(VISITS if name=="visits_M.csv" else OGLE+name,timeout=90)
        resp.raise_for_status()
        p.write_bytes(resp.content)
    return p.read_text(encoding="utf-8",errors="replace").splitlines()


def unit(coords):
    ra,dec = np.deg2rad(coords).T
    return np.stack([np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec)],axis=-1)


def geometry():
    visits = list(csv.DictReader(read("visits_M.csv")))
    names = [f"r{v['visit_id']}_0001_wfi{k:02d}_f146" for v in visits for k in range(1,19)]
    p = CACHE/"geometry.json"
    if not p.exists():
        rows = MastMissions(mission="roman_wfi").query_criteria(program="1018",exposure_type="WFI_IMAGE",
                                                                 select_cols=COLS,limit=30000)
        p.write_text(json.dumps([{k:str(r[k]) for k in rows.colnames} for r in rows]))
    data = json.loads(p.read_text())
    byname = {z["fileSetName"]:z for z in data}
    assert len(set(names))==795*18 and len(byname)==len(data)
    rows = [byname[k] for k in names]
    assert all("2" in r["productLevel"].split(", ") and r["s_region"].startswith("POLYGON ICRS") for r in rows)
    corners = np.array([np.fromstring(r["s_region"][12:],sep=" ").reshape(-1,2) for r in rows])
    c = unit(corners.reshape(-1,2)).reshape(*corners.shape[:2],3)
    normals = np.cross(c,np.roll(c,1,axis=1))
    normals /= np.linalg.norm(normals,axis=2)[:,:,None]
    normals *= np.sign(np.sum(normals*c.mean(1)[:,None,:],axis=2))[:,:,None]
    t = Time([r["exposure_start_time"] for r in rows[::18]],scale="utc",format="isot")
    # Geocentric HJD approximation only for planning. Use spacecraft positions for timing work.
    light_days = (get_body_barycentric("earth",t)-get_body_barycentric("sun",t)).xyz.to_value("au").T/173.1446327
    digest = hashlib.sha256("\n".join(r["fileSetName"]+" "+r["exposure_start_time"]+" "+r["s_region"]
                                     for r in rows).encode()).hexdigest()
    print("PID records, selected, other",len(data),len(rows),len(data)-len(rows))
    ctr = c.mean(axis=1)
    ctr /= np.linalg.norm(ctr,axis=1)[:,None]
    radius = np.linalg.norm(c-ctr[:,None,:],axis=2).max()+1e-8
    return normals,cKDTree(ctr),radius,t.jd+33/86400,light_days,dict(rows=len(data),selected=len(rows),sha256=digest,columns=COLS)


def main():
    CACHE.mkdir(exist_ok=True,parents=True)
    ids = {r.split()[0] for r in read("remarks.txt") if "double eclipsing variable" in r.lower()}
    elements = {r.split()[0]:r for r in read("ecl.dat") if r.strip()}
    normals,tree,radius,jd,light,ref = geometry()
    selected = []
    singles = []
    counts = Counter()
    for row in read("ident.dat"):
        name,kind,ra,dec = row.split()[:4]
        if name not in elements:
            continue
        h,m,s = map(float,ra.split(":"))
        d,b,c = map(float,dec.split(":"))
        point = unit(np.array([(h+m/60+s/3600)*15,d-b/60-c/3600]))
        nearby = tree.query_ball_point(point,radius)
        if not nearby:
            continue
        sides = normals[nearby]@point
        margin = np.rad2deg(np.arcsin(np.clip(sides.min(axis=1),-1,1)))*3600
        full = np.full(len(normals),-np.inf)
        full[nearby] = margin
        margin = full.reshape(-1,18)
        inside = margin.max(1)>=5
        if not inside.any():
            continue
        counts["with_margin"] += 1
        if inside[:216].any() and inside[216:].any():
            counts["both_epochs"] += 1
        line = elements[name]
        if "-" in line[34:46] or "-" in line[48:60] or "-" in line[62:67]:
            continue
        period,epoch = float(line[34:46]),float(line[48:60])
        if period<=0:
            continue
        phase = ((jd+light@point-epoch)/period+.5)%1-.5
        record = dict(id=name,kind=kind,ra=ra,dec=dec,period=period,hjd=epoch,
                      I=float(line[20:26]),depth=float(line[62:67]),epochs=[])
        for mask in (jd<jd[0]+5,jd>=jd[0]+5):
            hit = mask&inside
            entry = dict(n=int(hit.sum()),detectors=dict(Counter(str(x+1) for x in margin[hit].argmax(1))),
                         near_primary=int((hit&(abs(phase)<.04)).sum()),
                         near_quadrature=int((hit&(abs(phase)>.15)&(abs(phase)<.35)).sum()))
            record["epochs"].append(entry)
        if name in ids:
            selected.append(record)
        elif (kind=="NC" and 17<=record["I"]<=20.5 and record["depth"]>=.35 and
              all(z["near_primary"]>=6 and z["near_quadrature"]>=10 for z in record["epochs"])):
            singles.append(record)
    assert (jd<jd[0]+5).sum()==216
    hashes = {k:hashlib.sha256((CACHE/k).read_bytes()).hexdigest()
              for k in ("visits_M.csv","remarks.txt","ecl.dat","ident.dat")}
    counts["individual_screen"] = len(singles)
    print(counts,"double candidates",len(selected))
    out = dict(ogle=OGLE,visits=VISITS,sha256=hashes,mast=ref,flagged=len(ids),covered=len(selected),targets=selected,
               counts=dict(counts),individuals=sorted(singles,key=lambda z:-z["depth"]))
    (HERE/"coverage.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
