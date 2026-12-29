"""Find public Roman and JWST imaging of the HH 207 field using metadata alone."""
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import numpy as np
import requests
from astropy import units as u
from astropy.coordinates import SkyCoord
from astroquery.mast import MastMissions

HERE = Path(__file__).resolve().parent
CACHE = HERE.parents[1]/"data/cache/orion"
CACHE.mkdir(parents=True,exist_ok=True)
VISITS = "https://roman-docs.stsci.edu/files/278176899/278176932/1/1796739030505/visits_C.csv"
COLS = ["program","detector","optical_element","exposure_start_time","exposure_type","productLevel"]
FIELD = SkyCoord("05h35m12.58s -05d20m52.6s")
RA,DEC = FIELD.ra.deg,FIELD.dec.deg


def save(file,data):
    file.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf-8")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def skyvec(ra,dec):
    r,d = np.deg2rad(ra),np.deg2rad(dec)
    return np.stack([np.cos(r)*np.cos(d),np.sin(r)*np.cos(d),np.sin(d)],axis=-1)


def margin(poly,ra,dec):
    vertices = np.fromstring(poly.removeprefix("POLYGON ICRS "),sep=" ").reshape(-1,2)
    a = skyvec(*vertices.T)
    normals = np.cross(a,np.roll(a,1,axis=0))
    normals /= np.linalg.norm(normals,axis=1)[:,None]
    normals *= np.sign(normals@np.mean(a,axis=0))[:,None]
    return float(3600*np.rad2deg(np.arcsin(min(normals@skyvec(ra,dec)))))


def fetch():
    path = CACHE/"visits_C.csv"
    if not path.exists():
        r = requests.get(VISITS,timeout=45)
        r.raise_for_status()
        path.write_bytes(r.content)
    visits = list(csv.DictReader(path.read_text(encoding="utf-8").splitlines()))
    assert len(visits)==40 and all(v["car_execution"]=="CAR-916.5" for v in visits)
    g = CACHE/"geometry.json"
    if not g.exists():
        q = MastMissions(mission="roman_wfi").query_criteria(program="1083",exposure_type="WFI_IMAGE",
                                                             select_cols=COLS,limit=6000)
        save(g,[{k:str(r[k]) for k in q.colnames} for r in q])
    rows = json.loads(g.read_text())
    selected = {r["fileSetName"]:r for r in rows}
    expected = ["r"+v["visit_id"]+f"_{i:04d}_wfi{j:02d}_"+v["filters"][:4].lower()
                for v in visits for i in range(1,4) for j in range(1,19)]
    assert len(expected)==2160 and len(set(expected))==2160
    matches = []
    for dataset in expected:
        r = selected[dataset]
        assert "2" in r["productLevel"].split(", ")
        edge = margin(r["s_region"],RA,DEC)
        if edge<0:
            continue
        matches.append(dict(dataset=dataset,filter=r["optical_element"],start=r["exposure_start_time"],
                            edge_arcsec=round(edge,3),detector=r["detector"]))
    matches.sort(key=lambda z:z["start"])
    for band in sorted(set(k["filter"] for k in matches)):
        print(band,[(j["dataset"],j["edge_arcsec"]) for j in matches if j["filter"]==band])
    w = CACHE/"webb.json"
    if not w.exists():
        q = MastMissions(mission="jwst").query_region(FIELD,radius=2*u.arcsec,limit=1000)
        save(w,[{k:str(r[k]) for k in q.colnames} for r in q if r["instrume"]=="NIRCAM"])
    jw = json.loads(w.read_text())
    observations = [r for r in jw if "F162M" in r["opticalElements"] or "F212N" in r["opticalElements"]]
    public = [{k:r[k] for k in ("fileSetName","date_obs","opticalElements","productLevel","access")}
              for r in observations if r["access"]=="PUBLIC"]
    print("Webb filter matches",len(public),"public,",len(observations)-len(public),"excluded")
    footprint = "\n".join(k+" "+selected[k]["exposure_start_time"]+" "+selected[k]["s_region"] for k in expected)
    return dict(ra=RA,dec=DEC,visit_list=VISITS,visit_sha256=digest(path.read_bytes()),all_records=len(rows),
                selected_records=len(expected),geometry_sha256=digest(footprint.encode()),roman=matches,
                webb=public,webb_excluded=len(observations)-len(public))


if __name__=="__main__":
    save(HERE/"inventory.json",fetch())
