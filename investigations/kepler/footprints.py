"""Match nominal positions of Kepler DR25 targets to the Roman PID 1087 polygons."""
from collections import Counter,defaultdict
import csv
import hashlib
import io
import json
from pathlib import Path

from astroquery.mast import MastMissions
import numpy as np
import requests
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
CACHE = HERE.parents[1]/"data/cache/kepler"
OUT = HERE/"evidence"
VISITS = "https://roman-docs.stsci.edu/files/278176899/278176928/1/1796739030199/visits_E.csv"
TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
COLUMNS = ("kepid,kepoi_name,kepler_name,ra,dec,koi_disposition,koi_pdisposition,koi_score,"
           "koi_kepmag,koi_model_snr,koi_time0bk,koi_period,koi_duration,koi_depth,koi_prad,"
           "koi_num_transits,koi_tce_plnt_num")
QUERY = "select "+COLUMNS+" from q1_q17_dr25_koi order by kepid,kepoi_name"
SELECT = ["detector","program","optical_element","exposure_type","productLevel","exposure_start_time"]


def save(path, value):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(value,indent=2,allow_nan=False)+"\n",encoding="utf-8")


def table(name,url,params=None):
    file = CACHE/name
    if not file.exists():
        response = requests.get(url,params=params,timeout=120)
        response.raise_for_status()
        file.write_bytes(response.content)
    data = file.read_bytes()
    rows = list(csv.DictReader(io.StringIO(data.decode("utf-8-sig",errors="replace"))))
    return rows,dict(url=url,params=params,sha256=hashlib.sha256(data).hexdigest(),rows=len(rows))


def geometry(visits):
    file = CACHE/"geometry.json"
    if not file.exists():
        data = MastMissions(mission="roman_wfi").query_criteria(
            program="1087",exposure_type="WFI_IMAGE",select_cols=SELECT,limit=35000)
        save(file,[{c:str(r[c]) for c in data.colnames} for r in data])
    rows = sorted(json.loads(file.read_text()),key=lambda r:r["fileSetName"])
    names = [r["fileSetName"] for r in rows]
    expected = {f"r{v['visit_id']}_{j+1:04d}_wfi{k:02d}_f146"
                for v in visits for j in range(int(v["filters"][-1])) for k in range(1,19)}
    if set(names)!=expected or len(rows)!=len(expected):
        raise ValueError("Reconcile planned and delivered detector observations")
    for r in rows:
        if (r["program"]!="1087" or r["exposure_type"]!="WFI_IMAGE" or
                "2" not in r["productLevel"].split(", ") or not r["s_region"].startswith("POLYGON ICRS")):
            raise ValueError("Unexpected detector record")
    raw = "\n".join(r["fileSetName"]+" "+r["s_region"] for r in rows).encode("utf-8")
    provenance = dict(program="1087",exposure_type="WFI_IMAGE",select_cols=SELECT,limit=35000,
                      rows=len(rows),sorted_name_region_sha256=hashlib.sha256(raw).hexdigest())
    return names,np.array([np.fromstring(r["s_region"][12:],sep=" ").reshape(-1,2) for r in rows]),provenance


def unit(angles):
    ra,dec = np.moveaxis(np.deg2rad(angles),-1,0)
    return np.stack([np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec)],axis=-1)


def crossmatch(positions,polygons):
    """Small convex footprints. Measure signed spherical distance from the closest side."""
    corners = unit(polygons)
    center = np.mean(corners,axis=1)
    center /= np.linalg.norm(center,axis=1)[:,None]
    radius = np.max(np.linalg.norm(corners-center[:,None,:],axis=2))
    sides = np.cross(corners,np.roll(corners,1,axis=1))
    sides /= np.linalg.norm(sides,axis=2)[:,:,None]
    sides *= np.sign(np.sum(sides*center[:,None,:],axis=2))[:,:,None]
    points = unit(positions)
    nearby = cKDTree(center).query_ball_point(points,radius+1e-8)
    for p,indices in zip(points,nearby):
        distance = np.rad2deg(np.arcsin(np.min(sides[indices]@p,axis=1)))*3600
        yield [(i,float(d)) for i,d in zip(indices,distance) if d>=0]


def main():
    CACHE.mkdir(parents=True,exist_ok=True)
    visits,vref = table("visits_E.csv",VISITS)
    koi,kref = table("dr25.csv",TAP,dict(query=QUERY,format="csv"))
    names,polys,mref = geometry(visits)
    candidates = [r for r in koi if r["koi_pdisposition"]=="CANDIDATE" and
                  r["koi_disposition"] in ("CONFIRMED","CANDIDATE")]
    grouped = defaultdict(list)
    for r in candidates:
        if float(r["koi_model_snr"] or 0)>=20 and float(r["koi_num_transits"] or 0)>=8:
            grouped[r["kepid"]].append(r)
    multi = {k:v for k,v in grouped.items() if len(v)>=2}
    positions = [[float(v[0]["ra"]),float(v[0]["dec"])] for v in multi.values()]
    sample = []
    for (k,signals),matches in zip(multi.items(),crossmatch(positions,polys),strict=True):
        exposures = [dict(dataset=names[i],margin_arcsec=m) for i,m in matches if m>=5.]
        sample.append(dict(kepid=k,signals=signals,overlaps=len(matches),frames=exposures))
    covered = [t for t in sample if len(t["frames"])>=2]
    counts = dict(dr25_signals=len(koi),candidates=len(candidates),strong_signals=sum(map(len,grouped.values())),
                  strong_hosts=len(grouped),multiple_hosts=len(multi),any_overlap=sum(t["overlaps"]>0 for t in sample),
                  two_with_margin=len(covered),covered_signals=sum(len(t["signals"]) for t in covered),
                  frame_histogram=dict(sorted(Counter(len(t["frames"]) for t in sample).items())))
    print(counts)
    save(OUT/"sample.json",dict(stsci=vref,kepler=kref,mast=mref,counts=counts,systems=sample))


if __name__=="__main__":
    main()
