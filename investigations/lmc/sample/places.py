"""Choose one common off-target sky patch for each ordered detector pair."""
import argparse
import csv
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0,str(HERE.parent))
from coverage import CACHE, geometry, read, unit

SIDE = 181
EPOCHS = ("early","late")


def dump(name,data):
    (HERE/name).write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",
                           encoding="utf-8",newline="\n")


def cohort():
    return list(csv.DictReader((HERE/"sample.csv").read_text().splitlines()))


def build():
    CACHE.mkdir(parents=True,exist_ok=True)
    meta = json.loads((HERE.parent/"coverage.json").read_text())
    normals,_,_,jd,_,proof = geometry()
    assert proof == meta["mast"]
    assert hashlib.sha256((CACHE/"visits_M.csv").read_bytes()).hexdigest()==meta["sha256"]["visits_M.csv"]
    visits = [v["visit_id"] for v in csv.DictReader(read("visits_M.csv"))]
    normals = normals.reshape(len(visits),18,4,3)
    sample = cohort()
    targets = SkyCoord([v["ra_hms"] for v in sample],[v["dec_dms"] for v in sample],unit=("hourangle","deg"))
    pairs = defaultdict(list)
    for i,r in enumerate(sample):
        if r["role"]=="prospective":
            pairs[tuple(int(r["detector_"+s]) for s in EPOCHS)].append(i)
    patches = []
    assert len(pairs)==15
    for (a,b),indices in sorted(pairs.items()):
        # Use the anchor with the fewest primary samples. The same comparison
        # field and sky centres must work for both dates.
        ix = min(indices,key=lambda i:(int(sample[i]["near_primary_early"]),sample[i]["ogle"]))
        pos = targets[ix].directional_offset_by(np.arange(0,360,15)*u.deg,45*u.arcsec)
        xyz = pos.cartesian.xyz.value
        vertices = np.concatenate([normals[:216,a-1],normals[216:,b-1]])
        margin = np.rad2deg(np.arcsin((vertices@xyz).min(axis=(0,1))))*3600
        separation = pos[:,None].separation(targets[None,:]).arcsec.min(axis=1)
        select = int(np.argmax(np.where(separation>38,margin,-np.inf)))
        assert separation[select]>38 and margin[select]>18
        sky = pos[select]
        for other in patches:
            assert sky.separation(SkyCoord(*other["sky"],unit="deg")).arcsec > 38
        patches.append(dict(key=f"{a:02d}-{b:02d}",association=[sample[i]["ogle"] for i in indices],
                            sky=[float(sky.ra.deg),float(sky.dec.deg)],nearest_ogle_arcsec=round(float(separation[select]),3),
                            detector_margin_arcsec=round(float(margin[select]),3)))
    # First and last contiguous windows, opposite ends of the sequence.
    # Both include all the original sub-pointing variation in those windows.
    windows = dict(early=dict(test=list(range(6)),reference=list(range(206,216))),
                   late=dict(test=list(range(789,795)),reference=list(range(216,226))))
    jobs = []
    for p in patches:
        for epoch,det in zip(EPOCHS,p["key"].split("-")):
            for role,ixs in windows[epoch].items():
                for i in ixs:
                    jobs.append(dict(field=p["key"],epoch=epoch,role=role,index=i,
                                     dataset=f"r{visits[i]}_0001_wfi{det}_f146"))
    assert len(jobs)==480
    return dict(side=SIDE,fields=patches,windows=windows,
                jobs_digest=hashlib.sha256(json.dumps(jobs,sort_keys=True).encode()).hexdigest()),jobs


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--check",action="store_true")
    args=parser.parse_args()
    plan,jobs=build()
    if args.check:
        assert json.loads((HERE/"fields.json").read_text())==plan
    else:
        dump("fields.json",plan)
    print("Control fields",len(plan["fields"]),"cutouts",len(jobs),"unique images",len(set(t["dataset"] for t in jobs)))
    print("Smallest margin",min(f["detector_margin_arcsec"] for f in plan["fields"]))
    print("Closest target",min(f["nearest_ogle_arcsec"] for f in plan["fields"]))
