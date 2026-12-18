"""Acquire only the preselected training exposures for MOA-2011-BLG-274."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json

import numpy as np
from astropy.coordinates import SkyCoord

from verify_footprints import CACHE, OUT, RomanImage, write

EVENT = "MOA-2011-BLG-274"
SIDE = 257
HALF = SIDE//2
BASE = CACHE/EVENT/"discovery"
PLANES = ("data", "err", "dq")
LEDGER = OUT/"discovery_frames.json"


def terms(x, y):
    x, y = (np.asarray(x)-HALF)/HALF, (np.asarray(y)-HALF)/HALF
    return np.stack([x**i*y**j for i in range(4) for j in range(4-i)],axis=-1)


def tangent(wcs, xy0, pos):
    """Fit cubic pixel to east/north offsets. Test at a disjoint half-grid."""
    def grid(nodes):
        x,y = np.meshgrid(nodes,nodes)
        ra,dec = wcs(x.ravel()+xy0[0],y.ravel()+xy0[1])
        offsets = SkyCoord(*pos,unit="deg").spherical_offsets_to(SkyCoord(ra,dec,unit="deg"))
        return terms(x.ravel(),y.ravel()), np.column_stack([v.arcsec for v in offsets])
    a,b = grid(np.arange(0,SIDE,32))
    coeff = np.linalg.lstsq(a,b,rcond=None)[0]
    u,v = grid(np.arange(16,SIDE,32))
    err = np.linalg.norm(u@coeff-v,axis=1).max()
    if not err < 0.0001:
        raise ValueError("Inadequate astrometric interpolation")
    return coeff.tolist(), float(err)


def hashes(data):
    return {k:hashlib.sha256(data[k].tobytes()).hexdigest() for k in PLANES}


def acquire(row, base=BASE):
    name = row["dataset"]
    file = base/(name+".npz")
    meta = base/(name+".json")
    start = [round(row[k])-HALF for k in ("x","y")]
    if meta.exists() and file.exists():
        result = json.loads(meta.read_text())
        if result["header_sha256"] != row["header_sha256"] or result["xy0"] != start:
            raise ValueError("Stale cached cutout")
        with np.load(file,allow_pickle=False) as data:
            if result["hashes"] != hashes(data):
                raise ValueError("Damaged cached cutout")
        return result
    im = RomanImage(name,1054)
    try:
        if im.header_hash != row["header_sha256"] or im.version != row["version"]:
            raise ValueError(f"Different archive version for {name}")
        coeff,err = tangent(im.meta["wcs"],start,row["icrs_deg"])
        data = {k:im.patch(k,*start,SIDE) for k in PLANES}
        valid = np.isfinite(data["data"]) & np.isfinite(data["err"]) & (data["err"]>0)
        valid &= (data["dq"] & 3) == 0
        core = valid[HALF-2:HALF+3,HALF-2:HALF+3]
        result = dict(dataset=name,header_sha256=im.header_hash,xy0=start,
                      hashes=hashes(data),microjy_per_dn_s=row["microjy_per_dn_s"],
                      wcs_east_north_arcsec=coeff,wcs_interp_max_arcsec=err,
                      central_good=int(core.sum()),used=bool(core[2,2] and core.sum()>=20))
        np.savez_compressed(file,**data)
        write(meta,result)
        print(name, result["central_good"], "of 25 central pixels usable",flush=True)
        return result
    finally:
        im.close()


def selected(guided=False):
    days = ["2026-09-29","2026-09-30"] if guided else ["2026-09-15"]
    rows = json.loads((OUT/"wfi_headers.json").read_text())
    sample = sorted([r for r in rows if r["event"]==EVENT and
                     r["dataset"].endswith("_wfi07_f146") and r["start"][:10] in days],
                    key=lambda r:r["start"])
    if len(sample)!=(35 if guided else 10) or any(r["edge_pix"]<HALF or r["hga_move"] or
                              r["truncated"] or r["engineering"]!="OK" for r in sample):
        raise ValueError("Check discovery sample")
    return sample


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--guided",action="store_true")
    guided = parser.parse_args().guided
    base = BASE.parent/"guided" if guided else BASE
    ledger = OUT/"guided_frames.json" if guided else LEDGER
    base.mkdir(parents=True,exist_ok=True)
    sample = selected(guided)
    with ThreadPoolExecutor(4) as pool:
        frames = list(pool.map(lambda row:acquire(row,base),sample))
    output = dict(event=EVENT,icrs_deg=sample[0]["icrs_deg"],side=SIDE,frames=frames)
    if ledger.exists():
        old = json.loads(ledger.read_text())
        if [(r["dataset"],r["hashes"]) for r in old["frames"]] != [
                (r["dataset"],r["hashes"]) for r in frames]:
            raise ValueError("Published pixel hashes do not match")
    write(ledger,output)
    if sum(f["used"] for f in frames)<6:
        raise ValueError("Insufficient valid exposures")


if __name__=="__main__":
    main()
