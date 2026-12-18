"""Metadata-only screening for another M13 black widow. No image reader is used."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from statistics import median
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.time import Time
from astropy import units as u

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CAT = ROOT / "data/cache/hugs_ngc6205_meth1.txt"
# Orbital days, Wang et al. 2020 Table 2, Yin et al. 2025 Table 1,
# Li et al. 2025 timing table. H lacks a phase-connected ephemeris.
PERIODS = dict(A=None, B=1.259112631, C=None, D=.5914408990, E=.11261745834,
               F=1.378005120, G=.1205237188, H=None, I=18.233778)


def read(name):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def stars(fetch):
    info = json.loads((ROOT / "evidence/m13_hugs.json").read_text())
    if fetch and not CAT.exists():
        import requests
        r = requests.get(info["catalog"], timeout=120)
        r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest() == info["catalog_sha256"]
        CAT.parent.mkdir(parents=True, exist_ok=True)
        CAT.write_bytes(r.content)
    with CAT.open("rb") as f:
        assert hashlib.file_digest(f, "sha256").hexdigest() == info["catalog_sha256"]
    frame = pd.read_csv(CAT, sep=r"\s+", comment="#", header=None, usecols=[26, 30, 31, 33, 34, 35])
    return [frame[col].to_numpy() for col in frame]


def calculate(fetch=False):
    # This footprint inventory covers E and G only. Use their joint time grid as
    # a cadence benchmark for the other periods, never as coverage of those stars.
    seeds = {r["object"][-1]:r for r in read("seeds/m13.csv")}
    bands = [r for r in read("evidence/m13_inventory.csv") if r["optical_element"]=="F146"]
    headers = {r["dataset"]:r for r in read("evidence/m13_headers.csv")}
    result = {"period_days":PERIODS, "cadence":{}, "targets":{}}
    for month in ["2026-10", "2026-11"]:
        ts = [float(headers[r["fileSetName"]]["mid_mjd_utc"]) for r in bands
              if r["exposure_start_time"].startswith(month)]
        span = max(ts) - min(ts)
        result["cadence"][month] = dict(hours=24*span, cycles={k:span/p for k,p in PERIODS.items() if p})
    possible = [k for k,p in PERIODS.items() if p and
                all(d["cycles"][k] >= 2 for d in result["cadence"].values())]
    assert possible == ["E","G"]
    mag,used,good,ra,dec,ident = stars(fetch)
    for k in possible:
        s = seeds[k]
        assert float(s["period_days"]) == PERIODS[k]
        c = SkyCoord(s["ra_j2000_hms"],s["dec_j2000_dms"],unit=(u.hourangle,u.deg))
        years = (Time("J2015").mjd - (60256.228538 if k=="G" else 58397.0))/365.25
        c = c.spherical_offsets_by(-3.149*years*u.mas,-2.574*years*u.mas)
        sep = c.separation(SkyCoord(ra,dec,unit=u.deg)).arcsec
        order = np.argsort(sep)
        data = dict(neighbors=[], sampling={})
        for i in order[sep[order] <= 1]:
            data["neighbors"].append(dict(id=str(ident[i]),arcsec=round(float(sep[i]),5),
                                          f814w=float(mag[i]),found=int(used[i]),good=int(good[i])))
        for month in result["cadence"]:
            selected = [r for r in bands if r[k]=="1" and r["exposure_start_time"].startswith(month)]
            meta = [headers[r["fileSetName"]] for r in selected]
            phase = sorted((float(h["bmjd_tdb_"+k])-float(s["epoch_mjd"]))/PERIODS[k]%1 for h in meta)
            gaps = np.diff(phase+[phase[0]+1])
            data["sampling"][month] = dict(n=len(meta),largest_gap=float(max(gaps)),
                counts=np.histogram(phase,bins=np.linspace(0,1,11))[0].tolist(),
                median_exposure_s=median(float(h["effective_exposure_time"]) for h in meta))
        result["targets"][k] = data
    for data in result["targets"].values():
        nearest = data["neighbors"][0]
        # A magnitude-scale illustration only. HST F814W is not Roman F146.
        ujy = 3631e6 * 10**(-.4*(nearest["f814w"] + .423))
        data["contrast_example"] = dict(f814w_approx_ujy=round(ujy,3),
            fraction_for_006_ujy=round(.06/ujy,8),
            residual_ujy_at_200ppm=round(.0002*ujy,5))
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--fetch",action="store_true",help="Download the HUGS catalogue if absent")
    parser.add_argument("--check",action="store_true",help="Compare to the recorded screening data")
    args=parser.parse_args()
    result=calculate(args.fetch)
    dest=HERE/"screen.json"
    if args.check:
        assert json.loads(dest.read_text())==result
    else:
        dest.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n",encoding="utf-8",newline="\n")
    print(result["cadence"])
    for name,d in result["targets"].items():
        print(name,d["sampling"],len(d["neighbors"]),d["neighbors"][:6])
