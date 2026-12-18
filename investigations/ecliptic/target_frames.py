"""Predict where NMSR08 crosses the WFI09 edge and cache selected public pixels."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json

import numpy as np
import pandas as pd
from astropy.time import Time

from inventory import CACHE, OUT, RomanImage
from orbit_test import AS, T0, basis_and_offsets, download, independent, norm, observer

SIDE = 385
Y0 = 2250
KINDS = ("inside", "outside")


def paths(headers):
    catalog, _ = download()
    df = catalog[catalog.designation == "NMSR08"]
    basis, _ = basis_and_offsets(df)
    obs, _ = observer()
    times = Time([h["mid_utc"] for h in headers], scale="utc")
    t = (times.tdb - T0).to_value("day")
    if np.min(t) < obs.x[0] - 1e-6 or np.max(t) > obs.x[-1] + 1e-6:
        raise ValueError("Unexpected WFI09 timing difference")
    t = np.clip(t, obs.x[0], obs.x[-1])
    states = json.loads((OUT / "orbit_compatibility.json").read_text())["tracks"]["NMSR08"]["solutions"]
    result = {}
    for key in KINDS:
        s = states[key]
        tangent = independent(obs, basis, t, np.array(s["xyz_au"]),
                              np.array(s["velocity_au_day"]), s["rho_au"])
        v = basis[2] + tangent @ basis[:2] / AS
        result[key] = np.column_stack((np.rad2deg(np.arctan2(v[:, 1], v[:, 0])) % 360,
                                       np.rad2deg(np.arcsin(v[:, 2]/norm(v)))))
    return result


def process(item):
    row, coords, read_pixels = item
    name = row["dataset"]
    dest = CACHE / "edge" / (name + ".npz")
    meta = CACHE / "edge" / (name + ".json")
    if meta.exists() and (dest.exists() or not read_pixels):
        saved = json.loads(meta.read_text())
        if saved["version"] != row["version"] or any(
                abs(saved[k+"_ra"] - coords[k][0]) > 1e-9 or
                abs(saved[k+"_dec"] - coords[k][1]) > 1e-9 for k in KINDS):
            raise ValueError(f"Stale cache for {name}")
        return saved
    im = RomanImage(name, 1083)
    try:
        if im.version != row["version"] or im.header_hash != row["header_sha256"]:
            raise ValueError(f"Version changed for {name}")
        wcs = im.meta["wcs"]
        out = dict(dataset=name, version=im.version, mid_utc=row["mid_utc"],
                   hga=bool(row["hga_move"]), filter=name.split("_")[-1])
        for k, (ra, dec) in coords.items():
            x, y = wcs.invert(ra, dec, with_bounding_box=False)
            out.update({k+"_ra": float(ra), k+"_dec": float(dec),
                        k+"_x": float(x), k+"_y": float(y)})
        ph = im.meta["photometry"]
        out["microjy_per_dn_s"] = float(ph["conversion_megajanskys"] * ph["pixel_area"] * 1e12)
        if read_pixels:
            values = {k: im.patch(k, 0, Y0, SIDE) for k in ("data", "dq")}
            for k, v in values.items():
                out[k+"_sha256"] = hashlib.sha256(v.tobytes()).hexdigest()
            np.savez_compressed(dest, **values)
        meta.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
        return out
    finally:
        im.close()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--band", choices=["f146","f106","f158"], required=True)
    ap.add_argument("--pixels", action="store_true")
    args = ap.parse_args()
    (CACHE / "edge").mkdir(parents=True, exist_ok=True)
    headers = json.loads((OUT / "wfi09_headers.json").read_text())
    skies = paths(headers)
    jobs = [(r, {k: v[i] for k, v in skies.items()}, args.pixels)
            for i, r in enumerate(headers) if r["dataset"].endswith(args.band)]
    with ThreadPoolExecutor(4) as pool:
        rows = list(pool.map(process, jobs))
    df = pd.DataFrame(rows)
    df.to_csv(OUT / f"nmsr08_{args.band}_positions.csv", index=False)
    for k in KINDS:
        x = df[k+"_x"]
        print(k, args.band, round(x.iloc[0], 2), round(x.iloc[-1], 2),
              int((x>=0).sum()), "centers on detector,", int(((x>=5)&~df.hga).sum()), "with margin")


if __name__ == "__main__":
    main()
