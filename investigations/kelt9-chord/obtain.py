"""Rebuild the TESS measurement series. No archive access on import."""

import argparse
import csv
import hashlib
import io
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path("../../data/cache/k9")
TICS = {"T": 427761355, "H": 424865156, "K": 16740101}
SECTORS = {
    "T": [57, 58, 77, 84, 85],
    "H": [14, 15, 40, 41, 54, 55, 74, 75, 81, 82],
    "K": [14, 15, 41, 55, 75, 82],
    "F": [75, 82],
}
NAMES = {
    14: "2019198215352-0150",
    15: "2019226182529-0151",
    40: "2021175071901-0211",
    41: "2021204101404-0212",
    54: "2022190063128-0227",
    55: "2022217014003-0242",
    57: "2022273165103-0245",
    58: "2022302161335-0247",
    74: "2024003055635-0269",
    75: "2024030031500-0270",
    77: "2024085201119-0272",
    81: "2024196212429-0276",
    82: "2024223182411-0278",
    84: "2024274222008-0281",
    85: "2024300212641-0282",
}


def file(tag, s):
    a, b = NAMES[s].split("-")
    tic = TICS["K" if tag == "F" else tag]
    return f"tess{a}-s{s:04d}-{tic:016d}-{b}-" + (
        "a_fast-lc.fits" if tag == "F" else "s_lc.fits"
    )


def read(data, tag, s):
    from astropy.io import fits

    with fits.open(io.BytesIO(data)) as hd:
        head = hd[0].header
        h = hd[1].header
        col = hd[1].data
        dur = 20 if tag == "F" else 120
        assert head["TICID"] == TICS["K" if tag == "F" else tag] and head["SECTOR"] == s
        assert (
            h["TIMESYS"] == "TDB"
            and h["BJDREFI"] == 2457000
            and abs(h["TIMEDEL"] * 86400 - dur) < 0.1
        )
        t, f, g, q = [
            col[k].astype(float) for k in ("TIME", "SAP_FLUX", "PDCSAP_FLUX", "QUALITY")
        ]
        sha = hashlib.sha256()
        for x in (t, f, g, q):
            x[np.isnan(x)] = np.nan
            sha.update(x.astype("<f8").tobytes())
        ok = np.isfinite(t + f + g) & (q == 0) & (f > 0) & (g > 0)
        a = np.stack(
            [
                np.rint((t[ok] - t[ok][0]) * 86400000),
                *[np.rint((x[ok] / np.median(x[ok]) - 1) * 1e7) for x in (f, g)],
            ]
        ).astype(np.int64)
        a[0] = np.diff(a[0], prepend=0)
        assert np.max(abs(a)) < 2**31 and np.min(a[0, 1:]) > 0
        record = [
            tag,
            s,
            file(tag, s),
            sha.hexdigest(),
            head["CAMERA"],
            head["CCD"],
            dur,
            len(t),
            ok.sum(),
            t[ok][0],
            h["TSTART"],
            h["TSTOP"],
            h.get("CROWDSAP", ""),
        ]
        return record, a.astype(np.int32)


def one(job):
    import requests

    tag, s = job
    name = file(tag, s)
    path = ROOT / name
    if path.exists():
        return read(path.read_bytes(), tag, s)
    for i in range(4):
        try:
            r = requests.get(
                "https://mast.stsci.edu/api/v0.1/Download/file/",
                params={"uri": "mast:TESS/product/" + name},
                timeout=(15, 90),
            )
            r.raise_for_status()
            out = read(r.content, tag, s)
            path.write_bytes(r.content)
            print(tag, s, out[0][7:9], flush=True)
            return out
        except (OSError, ValueError, requests.RequestException) as exc:
            print(tag, s, str(exc)[:140], flush=True)
            if i == 3:
                raise
            time.sleep(2**i)


def build(step):
    ROOT.mkdir(exist_ok=True, parents=True)
    jobs = [
        (tag, s)
        for tag, seq in SECTORS.items()
        for s in seq
        if tag in ("T", "H") or step == "all" or (step == "early" and s < 75)
    ]
    with ThreadPoolExecutor(4) as pool:
        results = list(pool.map(one, jobs))
    series = {}
    dest = ROOT / ("manifest-" + step + ".csv")
    with dest.open("w", newline="") as fp:
        w = csv.writer(fp, lineterminator="\n")
        w.writerow(
            [
                "star",
                "sector",
                "product",
                "science_sha256",
                "camera",
                "ccd",
                "cadence_s",
                "total",
                "good",
                "start_btjd",
                "tstart",
                "tstop",
                "crowdsap",
            ]
        )
        for rec, a in results:
            w.writerow(rec)
            series[rec[0] + str(rec[1])] = a
    np.savez_compressed(ROOT / (step + ".npz"), **series)
    return dest, series


# Post-test cross-check of *published* single-sector SPOC Data Validation
# estimates (TOI 1150.01). Include the earlier processing of the first two.
DV = {
    14: ("2019199201929", [240, 290, 745]),
    15: ("2019227203528", [245, 297, 752]),
    41: ("2021205113501", [511]),
    55: ("2022217141447", [651]),
    75: ("2024030064025", [848]),
    82: ("2024223211538", [919]),
}


def published():
    import xml.etree.ElementTree as ET

    import requests

    for s, (stamp, versions) in DV.items():
        for version in versions:
            name = (
                f"tess{stamp}-s{s:04d}-s{s:04d}-0000000016740101-{version:05d}_dvr.xml"
            )
            path = ROOT / name
            if not path.exists():
                u = f"https://stpubdata.s3.us-east-1.amazonaws.com/tess/public/tid/s{s:04d}/0000/0000/1674/0101/"
                reply = requests.get(u + name, timeout=90)
                reply.raise_for_status()
                if ET.fromstring(reply.content).get("ticId") != "16740101":
                    raise ValueError(name)
                path.write_bytes(reply.content)
            root = ET.parse(path).getroot()
            fit = root.find(".//{*}allTransitsFit")
            assert (
                root.get("ticId") == "16740101"
                and fit.get("planetNumber") == "1"
                and fit.get("fullConvergence") == "true"
            )
            pars = {z.get("name"): z for z in fit.iter() if z.get("name")}
            assert abs(float(pars["orbitalPeriodDays"].get("value")) - 1.48112) < 0.001
            z = pars["transitDurationHours"]
            print(
                name,
                *(round(float(z.get(k)) * 60, 4) for k in ("value", "uncertainty")),
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("step", choices=["controls", "early", "all", "published"])
    args = p.parse_args()
    if args.step == "published":
        ROOT.mkdir(exist_ok=True, parents=True)
        published()
        raise SystemExit(0)
    path, series = build(args.step)
    if args.step == "all" and Path("manifest.csv").exists():
        assert path.read_text() == Path("manifest.csv").read_text()
        with np.load("series.npz") as z:
            assert set(z.files) == set(series)
            for k, v in series.items():
                np.testing.assert_array_equal(z[k], v)
        print("Reproduced manifest and measurement series.")
