"""Roman dataset K. Establish the observing window and predict known movers."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
import json
from pathlib import Path
import re
import sys

from astropy import units as u
from astropy.coordinates import get_body_barycentric_posvel, SkyCoord
from astropy.time import Time
import numpy as np
import requests

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from roman_cutout import RomanImage

OUT = HERE / "evidence"
CACHE = ROOT / "data/cache/ecliptic"
VISITS = "https://roman-docs.stsci.edu/files/278176851/278176860/1/1796739026414/visits_K.csv"
JPL = "https://ssd-api.jpl.nasa.gov/sb_ident.api"


def save(path, data):
    path.parent.mkdir(exist_ok=True, parents=True)
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def visits():
    source = OUT / "visits_K.csv"
    if not source.exists():
        r = requests.get(VISITS, timeout=45)
        r.raise_for_status()
        source.parent.mkdir(parents=True, exist_ok=True)
        source.write_bytes(r.content)
    raw = source.read_bytes()
    # The multiplication sign in this archive CSV is not consistently UTF-8.
    rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig", errors="replace"))))
    result = []
    for v in rows:
        filt, count = re.fullmatch(r"(F\d{3})\D+(\d+)", v["filters"]).groups()
        if not re.fullmatch(r"01083\d{14}", v["visit_id"]):
            raise ValueError(v["visit_id"])
        result.append(dict(visit=v["visit_id"], band=filt, count=int(count),
                           start=v["start_utc"], ra=float(v["wfi_cen_ra"]), dec=float(v["wfi_cen_dec"])))
    if [(v["band"], v["count"]) for v in result] != [("F146", 24), ("F106", 48), ("F158", 48)]:
        raise ValueError("Unexpected cadence in visit file")
    save(OUT / "visits.json", dict(url=VISITS, sha256=hashlib.sha256(raw).hexdigest(), rows=result))
    return result


def dataset(visit, detector, i):
    return f"r{visit['visit']}_{i:04d}_wfi{detector:02d}_{visit['band'].lower()}"


def header(name):
    dest = CACHE / "headers" / (name + ".json")
    if dest.exists():
        return json.loads(dest.read_text())
    image = RomanImage(name, program=1083)
    try:
        e = image.meta["exposure"]
        t = e["start_time"] + (e["end_time"] - e["start_time"]) / 2
        state = image.meta["ephemeris"]
        if state["ephemeris_reference_frame"] != "ICRS/BCRS" or t.scale != "utc":
            raise ValueError("Unexpected coordinate frame or time scale")
        dt = (t.mjd - state["time"]) * 86400
        if abs(dt) > 300:
            raise ValueError("Spacecraft state too far from image midpoint")
        vel = np.array([state["velocity_" + a] for a in "xyz"])
        pos = np.array([state["spatial_" + a] for a in "xyz"]) + dt * vel
        x = np.array([2043.5, 0, 4087, 4087, 0])
        y = np.array([2043.5, 0, 0, 4087, 4087])
        ra, dec = image.meta["wcs"](x, y)
        row = dict(dataset=name, mid_utc=t.isot, effective_s=float(e["effective_exposure_time"]),
                   readout=e["ma_table_name"], quality=e["engineering_quality"],
                   hga_move=bool(e["hga_move"]), truncated=bool(e["truncated"]),
                   center_and_corners_deg=np.column_stack([ra, dec]).tolist(),
                   roman_bary_km=pos.tolist(), roman_bary_km_s=vel.tolist(), dt_s=float(dt),
                   version=image.version, etag=image.etag, header_sha256=image.header_hash,
                   bytes=image.size, pipeline=image.meta["calibration_software_version"],
                   crds=image.meta["ref_file"]["crds"]["context"])
        save(dest, row)
        return row
    finally:
        image.close()


def identify(row, detector):
    t = Time(row["mid_utc"], scale="utc")
    sun, v_sun = get_body_barycentric_posvel("sun", t.tdb)
    heliocentric = (row["roman_bary_km"] * u.km - sun.xyz).to_value(u.au)
    velocity = (row["roman_bary_km_s"] * u.km / u.s - v_sun.xyz).to_value(u.au / u.day)
    sky = SkyCoord(*row["center_and_corners_deg"][0], unit="deg")
    params = {
        "obs-time": t.isot[:19].replace("T", "_"),
        "xobs-hel": ",".join(f"{x:.13f}" for x in np.r_[heliocentric, velocity]),
        "fov-ra-center": sky.ra.to_string(unit=u.hourangle, sep="-", precision=2, pad=True),
        "fov-dec-center": sky.dec.to_string(sep="-", precision=2, pad=True).replace("-", "M", 1)
                          if sky.dec.deg < 0 else sky.dec.to_string(sep="-", precision=2, pad=True),
        "fov-ra-hwidth": "0.14", "fov-dec-hwidth": "0.14",
        # Bright known sources are controls only. A magnitude cut cannot vet discoveries.
        "mag-required": "true", "vmag-lim": "24", "two-pass": "true",
        "suppress-first-pass": "true",
    }
    r = requests.get(JPL, params=params, timeout=240)
    if not r.ok:
        raise RuntimeError(f"SB Identification returned {r.status_code}: {r.text[:240]}")
    result = r.json()
    if "error" in result or "fields_second" not in result:
        raise ValueError(str(result)[:400])
    save(OUT / f"wfi{detector:02d}_identification.json",
         dict(url=r.url, dataset=row["dataset"], query=params, response=result))
    count = len(result["data_second_pass"])
    if int(result["n_second_pass"]) != count:
        raise ValueError("Catalog row count mismatch")
    print(count, "predictions within the search box, including positions outside WFI01")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--detector", type=int, default=1, choices=range(1, 19))
    parser.add_argument("--known", action="store_true")
    parser.add_argument("--headers", action="store_true")
    args = parser.parse_args()
    plans = visits()
    if args.known:
        identify(header(dataset(plans[0], args.detector, 12)), args.detector)
    if args.headers:
        names = [dataset(v, args.detector, i) for v in plans for i in range(1, v["count"] + 1)]
        with ThreadPoolExecutor(4) as pool:
            records = list(pool.map(header, names))
        save(OUT / f"wfi{args.detector:02d}_headers.json", records)
        print(len(records), "headers", records[0]["mid_utc"], records[-1]["mid_utc"])


if __name__ == "__main__":
    main()
