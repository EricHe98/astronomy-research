"""Check each WFI pointing using its ASDF transform. Inventory independent HST/JWST observations."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import json
import sys

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.time import Time
from astroquery.mast import Observations

from coverage import OUT, ROOT, RADIUS

sys.path.insert(0, str(ROOT.parents[1]/"scripts"))
from roman_cutout import RomanImage

CACHE = ROOT.parents[1]/"data/cache/microlensing"


def write(path, result):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n",encoding="utf-8")


def project(pair):
    event, row = pair
    name = row["fileSetName"]
    pos = [event["ra_deg"],event["dec_deg"]]
    path = CACHE/event["name"]/(name+".json")
    if path.exists():
        current = json.loads(path.read_text())
        if current["icrs_deg"] == pos:
            return current
    im = RomanImage(name, int(row["program"]))
    try:
        e = im.meta["exposure"]
        x,y = im.meta["wcs"].invert(*pos,with_bounding_box=False)
        _,_,ny,nx = im.planes["data"]
        edge = min(x,y,nx-1-x,ny-1-y)
        ph = im.meta["photometry"]
        info = dict(event=event["name"],dataset=name,icrs_deg=pos,x=float(x),y=float(y),
                    edge_pix=float(edge),engineering=e["engineering_quality"],
                    truncated=bool(e["truncated"]),hga_move=bool(e["hga_move"]),
                    effective_s=float(e["effective_exposure_time"]),start=e["start_time"].utc.isot,
                    microjy_per_dn_s=float(ph["conversion_megajanskys"]*ph["pixel_area"]*1e12),
                    pipeline=im.meta["calibration_software_version"],
                    crds=im.meta["ref_file"]["crds"]["context"],version=im.version,
                    header_sha256=im.header_hash,etag=im.etag)
        write(path, info)
        return info
    finally:
        im.close()


def independent(events):
    result = {}
    for e in events:
        pos = SkyCoord(e["ra_deg"],e["dec_deg"],unit="deg")
        data = Observations.query_region(pos,radius=RADIUS*u.arcsec)
        keep = []
        for r in data:
            if str(r["obs_collection"]) not in ("HST","JWST"):
                continue
            row = {k:str(r[k]) for k in ("obs_collection","instrument_name","proposal_id",
                       "obs_id","obsid","filters","calib_level","dataRights","t_min","t_max","t_exptime")}
            if row["t_min"] != "--":
                row["first_utc"] = Time(float(row["t_min"]),format="mjd").utc.isot
            keep.append(row)
        result[e["name"]] = sorted(keep,key=lambda r:r["obs_id"])
        for row in keep:
            print(e["name"],row["obs_id"],row["first_utc"],row["filters"],row["dataRights"],flush=True)
    write(OUT/"external_epochs.json",dict(queried_utc=datetime.now(timezone.utc).date().isoformat(),
                                          radius_arcsec=RADIUS,observations=result))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--external", action="store_true")
    args = ap.parse_args()
    events = [e for e in json.loads((OUT/"coverage.json").read_text())["events"] if e["frames"]]
    if args.external:
        independent(events)
    else:
        jobs = [(e, r) for e in events for r in e["frames"]]
        with ThreadPoolExecutor(4) as workers:
            rows = list(workers.map(project,jobs))
        write(OUT/"wfi_headers.json",rows)
        for event in events:
            subset = [r for r in rows if r["event"] == event["name"]]
            print(event["name"],len(subset),"minimum edge distance",min(r["edge_pix"] for r in subset),
                  "pixels. Quality flags",sum(r["truncated"] or r["hga_move"] or
                                              r["engineering"]!="OK" for r in subset))
