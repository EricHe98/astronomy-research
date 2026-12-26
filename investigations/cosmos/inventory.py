"""Select independent, public exposures by footprint and date. No pixel reads."""
from pathlib import Path
import json
import hashlib

import numpy as np
from astropy.coordinates import SkyCoord
from astropy import units as u
from astroquery.mast import MastMissions

HERE = Path(__file__).resolve().parent
CACHE = HERE.parents[1]/"data/cache/cosmos"
CACHE.mkdir(parents=True,exist_ok=True)
FIELD = SkyCoord("09h59m21.768s +02d06m38.33s")
RA,DEC = FIELD.ra.deg,FIELD.dec.deg
POS = np.array([[.702,-.132],[.617,.382],[-.067,.727],[-.468,-.507]])
COLS = ["program","detector","optical_element","exposure_start_time","exposure_type","productLevel"]


def save(path,data):
    path.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf-8",newline="\n")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def skyvec(ra,dec):
    r,d = np.deg2rad(ra),np.deg2rad(dec)
    return np.stack([np.cos(r)*np.cos(d),np.sin(r)*np.cos(d),np.sin(d)],axis=-1)


def margin(poly):
    vertices = np.fromstring(poly.removeprefix("POLYGON ICRS "),sep=" ").reshape(-1,2)
    a = skyvec(*vertices.T)
    normals = np.cross(a,np.roll(a,1,axis=0))
    normals /= np.linalg.norm(normals,axis=1)[:,None]
    normals *= np.sign(normals@np.mean(a,axis=0))[:,None]
    return float(3600*np.rad2deg(np.arcsin(min(normals@skyvec(RA,DEC)))))


def select():
    g = CACHE/"geometry.json"
    if not g.exists():
        q = MastMissions(mission="roman_wfi").query_criteria(
            coordinates=SkyCoord(150.21,2.28,unit="deg"),radius=.5*u.deg,
            exposure_type="WFI_IMAGE",select_cols=COLS,limit=9000)
        if len(q)>=9000:
            raise RuntimeError("Query truncated")
        save(g,[{k:str(r[k]) for k in q.colnames} for r in q])
    rows = json.loads(g.read_text())
    chosen = []
    for r in rows:
        start = r["exposure_start_time"]
        if r["program"] not in {"1049","1091","1095"} or start>="2026-12-16":
            continue
        edge = margin(r["s_region"])
        if edge<6 or "2" not in r["productLevel"].replace(" ","").split(","):
            continue
        chosen.append(dict(dataset=r["fileSetName"],band=r["optical_element"],start=start,
                           edge_arcsec=round(edge,3),detector=r["detector"],
                           group="roman1" if start<"2026-12" else "roman2"))
    w = CACHE/"jw.json"
    if not w.exists():
        q = MastMissions(mission="jwst").query_region(FIELD,radius=2*u.arcsec,limit=4000)
        save(w,[{k:str(r[k]) for k in q.colnames} for r in q if str(r["productLevel"])=="3"
                and r["access"]=="PUBLIC" and r["instrume"]=="NIRCAM"])
    for r in json.loads(w.read_text()):
        if r["program"] not in {"1727","5893"} or r["date_obs"]>="2026-06":
            continue
        for band in ["F115W","F150W","F200W"]:
            if band in r["opticalElements"]:
                chosen.append(dict(dataset=r["fileSetName"]+"_clear-"+band.lower()+"_i2d.fits",
                                   band=band,start=r["date_obs"],detector="NIRCAM",
                                   group="webb2" if r["date_obs"]>"2026" else "webb1"))
    chosen.sort(key=lambda r:(r["start"],r["dataset"]))
    assert len(set(r["dataset"] for r in chosen))==len(chosen)
    print({g:sum(r["group"]==g for r in chosen) for g in ("webb1","roman1","webb2","roman2")})
    return dict(ra=RA,dec=DEC,images=chosen)


if __name__=="__main__":
    save(HERE/"inventory.json",select())
