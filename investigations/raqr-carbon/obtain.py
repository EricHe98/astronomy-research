"""Rebuild cache from official IUE and HST products only."""

import csv
import gzip
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests

C = Path("../../data/cache")
URL = "https://mast.stsci.edu/api/v0.1/Download/file/"


def targets():
    with open("targets.csv") as f:
        return list(csv.DictReader(f))


def download(pair):
    name, uri = pair
    cache = C / name
    if cache.exists():
        return
    for i in range(4):
        try:
            if uri.startswith("mast:IUE") and i % 2:
                r = requests.get(
                    "https://archive.stsci.edu/"
                    + uri.split("/url/")[1].replace(
                        "missions/", "pub/" if i == 3 else "missions/"
                    ),
                    timeout=(12, 90),
                )
            else:
                r = requests.get(
                    URL,
                    params={
                        "uri": uri.replace("/missions/", "/pub/") if i == 2 else uri
                    },
                    timeout=(12, 90),
                )
            r.raise_for_status()
            raw = r.content
            if raw[:2] == b"\x1f\x8b":
                raw = gzip.decompress(raw)
            if not raw.startswith(b"SIMPLE"):
                raise ValueError("Unexpected data product")
            tmp = cache.with_suffix(cache.suffix + ".part")
            tmp.write_bytes(raw)
            tmp.replace(cache)
            return
        except (requests.RequestException, OSError, ValueError) as e:
            if i == 3:
                raise
            print(name, str(e)[:95], flush=True)
            time.sleep(3 * (1 + i))


def iueurl(name):
    return (
        name + ".mxhi",
        f"mast:IUE/url/missions/iue/data/swp/{int(name[3:]) // 1000}000/{name}.mxhi.gz",
    )


def fetch(pairs):
    C.mkdir(exist_ok=True, parents=True)
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(download, pairs))


def hst(names):
    fetch([(name, "mast:HST/product/" + name) for name in names])


def visits():
    out = []
    for row in targets():
        if (
            row["dataRights"] == "PUBLIC"
            and row["role"] in ["first", "reserve1", "reserve2"]
            and row["filters"] == "G160M"
        ):
            out.append(row["obs_id"][:-2])
    assert len(out) == 3
    return out


def uvnames(prefix):
    return [prefix + "60_x1dsum.fits", prefix + "50_x1dsum.fits"] + [
        prefix + "60_x1dsum" + str(n) + ".fits" for n in range(1, 5)
    ]


def photons(p):
    from astropy.io import fits

    return [
        fits.getval(C / f, "ROOTNAME").lower() + "_corrtag_b.fits"
        for f in uvnames(p)[2:]
    ]


def nuvnames(prefix):
    return [prefix + str(i) + "0_x1dsum.fits" for i in range(1, 5)]


def nmaps(fn, k):
    import numpy as np
    from astropy.io import fits

    with fits.open(C / fn) as h:
        rec = h[1].data
        b = h[1].header
        assert b["SDQFLAGS"] == 152 and len(h["GTI"].data) == 1
        lo, hi = h["GTI"].data[0]
        flag = (rec["DQ"] & 152) == 0
        good = (rec["TIME"] >= lo) & (rec["TIME"] <= hi) & flag
        trace = b["SP_LOC_B"] + b["SP_SLP_B"] * (rec["XFULL"].astype(float) - 512.0)
        w = rec["WAVELENGTH"][good].astype(float)
        delta = rec["YFULL"][good] - trace[good]
        cen, half = (1908, 3) if k == 1 else (2326, 4)
        bins = [
            np.arange(-45.5, 46),
            np.linspace(cen - half - 3, cen + half + 3, (2 * half + 6) * 20 + 1),
        ]
        return np.histogram2d(delta, w, bins=bins)[0].astype("i4") / b["EXPTIME"]


CAMERA = ["ie8703010", "ieaoa1020", "iew9010g0"]


def wfc(file):
    import numpy as np
    from astropy.io import fits
    from astropy.wcs import WCS

    with fits.open(C / file) as h:
        assert (
            h[0].header["FILTER"] == "FQ232N" and h[0].header["TARGNAME"] == "V-R-AQR"
        )
        t = h["SCI"]
        w = WCS(t.header)
        x, y = np.rint(w.all_world2pix([[355.9563, -15.2847]], 0)[0]).astype(int)
        box = np.s_[y - 100 : y + 101, x - 100 : x + 101]
        return np.stack([t.data[box], h["WHT"].data[box]]), {
            "date": h[0].header["DATE-OBS"],
            "cd": (w.pixel_scale_matrix * 3600).tolist(),
            "xy": [int(x), int(y)],
            "seconds": h["HDRTAB"].data["EXPTIME"].astype(float).tolist(),
        }


ACQ = ["lf7801diq", "lf7851ueq", "lf7852uhq"]

STANDARDS = ["lev0m2", "lf4sm1", "lf4sm2", "lfiam1", "lfiam2", "lfklm1"]


def standards():
    import numpy as np
    from astropy.io import fits

    defs = [p + "0" + g + "0_x1dsum.fits" for p in STANDARDS for g in "24"]
    hst(defs)
    files = []
    for name in defs:
        with fits.open(C / name) as h:
            a = h[0].header
            assert a["TARGNAME"] == "G191B2B" and a["APERTURE"] == "PSA"
            files.append(a["ROOTNAME"] + "_corrtag.fits")
    hst(files)
    rows = []
    for name, fn in zip(defs, files):
        with fits.open(C / name) as h, fits.open(C / fn) as c:
            center = h[0].header["CENWAVE"]
            assert center in (1921, 2410)
            assert len(c["GTI"].data) == 1 and c[1].header["EXPTIME"] > 0
            b = c[1].header
            t = h[1].data[1]
            assert t["SEGMENT"] == "NUVB"
            use = (
                (abs(t["WAVELENGTH"] - center) < 5) & (t["DQ_WGT"] > 0) & (t["DQ"] == 0)
            )
            mean = np.mean(t["FLUX"][use].astype(float)) * 1e12
            events = c[1].data
            mask = (abs(events["WAVELENGTH"] - center) < 5) & (
                (events["DQ"] & 152) == 0
            )
            lo, hi = c["GTI"].data[0]
            mask &= (events["TIME"] >= lo) & (events["TIME"] <= hi)
            delta = (
                events["YFULL"][mask].astype(float)
                - b["SP_LOC_B"]
                - b["SP_SLP_B"] * (events["XFULL"][mask].astype(float) - 512.0)
            )
            z = np.histogram(delta, np.arange(-28.5, 29))[0]
            rows.append([b["EXPSTART"], center, mean, z.sum(), *z])
    return np.array(rows)


def continuum(seg, setting):
    """Fixed, common wavelength support. Retain 1 Å medians for offline quantiles."""
    import numpy as np

    bounds = {
        "6": {"FUVA": (1611, 1788), "FUVB": (1419, 1598)},
        "1": {"NUVA": (1793, 1834), "NUVB": (1896, 1936), "NUVC": (2001, 2040)},
        "2": {"NUVA": (2212, 2250), "NUVB": (2309, 2346), "NUVC": (2407, 2443)},
    }[setting]
    assert len(seg.data) == len(bounds)
    cuts = {}
    for row in seg.data:
        name = row["SEGMENT"]
        lo, hi = bounds[name]
        x, y = row["WAVELENGTH"], row["FLUX"].astype(float) * 1e14
        good = ((row["DQ"] & seg.header["SDQFLAGS"]) == 0) & (row["DQ_WGT"] > 0)
        good &= np.isfinite(y) & (x >= lo) & (x < hi)
        bins = np.arange(lo, hi)
        label = np.floor(x[good]).astype(int)
        values = y[good]
        cnt = np.array([(label == b).sum() for b in bins])
        assert np.all(cnt > 5)
        med = np.array([np.median(values[label == b]) for b in bins])
        cuts["cont" + setting + name[-1]] = np.vstack([bins, med, cnt])
        if name == "FUVA":
            use = good & (abs(x - 1640.42) < 5)
            assert np.max(np.diff(x[use])) < 0.025
            cuts["He"] = np.vstack([x[use], y[use]])
    return cuts


def load_all():
    import json

    import numpy as np
    from astropy.io import fits

    from legacy import TEST, iue
    from spectra import displaced, extract

    rows = [r for r in targets() if r["dataRights"] == "PUBLIC"]
    swp = [r["obs_id"] for r in rows if r["instrument_name"] == "SWP"]
    gh = [r["obs_id"] for r in rows if r["instrument_name"] == "HRS/2"]
    fuv = visits()[:2]
    allcos = [name for p in visits() for name in uvnames(p) + nuvnames(p)]
    fetch([iueurl(n) for n in swp])
    hst(
        [n + "_" + s + ".fits" for n in gh for s in ["c0f", "c1f"]]
        + [n + "_" + s + ".fits" for n in gh[:2] for s in ["c2f", "cqf"]]
    )
    hst(allcos + [r + "_rawacq.fits" for r in ACQ])
    jifs = [
        p + g + "0_jif.fits"
        for p in visits()
        for g in ("56" if p in fuv else "") + ("12" if p != visits()[1] else "")
    ]
    hst(jifs + [f for p in fuv for f in photons(p)])
    pack = {}
    log = {}
    for name in swp:
        rec = iue(C / (name + ".mxhi"))
        for i, (w, d, f, q) in enumerate(rec if name in TEST else rec[:1]):
            pack[name + str(i)] = np.r_[w, d, f, q]
    for n in gh:
        w, y = [fits.getdata(C / (n + "_" + s + ".fits")) for s in ["c0f", "c1f"]]
        log[n] = {"peak": int(np.argmax(y)), "limits": [float(w.min()), float(w.max())]}
        if w.min() < 1548 < w.max():
            e, q = [fits.getdata(C / (n + "_" + s + ".fits")) for s in ["c2f", "cqf"]]
            pack[n] = np.array([w, y.astype(float) * 1e14, e.astype(float) * 1e14, q])

    def nuv(n, seg):
        assert seg.header["SDQFLAGS"] == 152
        t = seg.data[1]
        assert t["SEGMENT"] == "NUVB"
        k = {"n1": 1908, "n2": 2326}[n[2:4]]
        assert t["WAVELENGTH"].min() < k - 10 < k + 10 < t["WAVELENGTH"].max()
        m = abs(t["WAVELENGTH"] - k) < 10
        pack[n] = np.array(
            [
                t[b][m].astype(float) * fac
                for b, fac in [
                    ("WAVELENGTH", 1),
                    ("FLUX", 1e14),
                    ("ERROR", 1e14),
                    ("DQ", 1),
                    ("DQ_WGT", 1),
                    ("GROSS", 1),
                ]
            ]
        )

    for i, p in enumerate(visits()):
        yr = str(i + 24)
        for fn in uvnames(p) + nuvnames(p):
            with fits.open(C / fn) as h:
                a, b = h[0].header, h[1].header
                assert (
                    a["PROPOSID"] == 17451
                    and a["APERTURE"] == "PSA"
                    and abs(b["ORIENTAT"] - 94.87) < 0.02
                    and a["ASN_ID"].lower() == fn[:9]
                    and a["FILENAME"].lower() == fn
                )
                log[fn] = {
                    "source": a["ROOTNAME"],
                    "aperture": a["APERTURE"],
                    "orientat": b["ORIENTAT"],
                    "target_deg": [a["RA_TARG"], a["DEC_TARG"]],
                    "quality": a["QUALITY"],
                    "flag": b["EXPFLAG"],
                    "utc": b["DATE-OBS"],
                    "mjd": b["EXPSTART"],
                    "seconds": b["EXPTIME"],
                    "rows": len(h[1].data),
                    "cal": a["CAL_VER"],
                    "counts": int(sum(np.sum(r["GCOUNTS"]) for r in h[1].data)),
                }
                if not len(h[1].data):
                    assert b["EXPTIME"] == 0
                    continue
                g = fn[7]
                if g in "126" and fn.endswith("_x1dsum.fits"):
                    for key, z in continuum(h[1], g).items():
                        pack[yr + key] = z
                if g in "12":
                    nuv(yr + "n" + g, h[1])
                if g not in "56":
                    continue
                assert b["SDQFLAGS"] == 8346 and b["EXPTIME"] > 0
                fp = fn.removesuffix(".fits").split("sum")[1]
                for key, s in extract(C / fn).items():
                    if fp and key != "C":
                        continue
                    pack[yr + key + fp] = s
                if g == "6" and not fp:
                    t = h[1].data[1]
                    assert t["SEGMENT"] == "FUVB"
                    for start, s in displaced(
                        *[
                            t[key].astype(float)
                            for key in ("WAVELENGTH", "FLUX", "ERROR", "DQ", "DQ_WGT")
                        ]
                    ):
                        pack[yr + "bg" + str(int(start))] = s
        fn = ACQ[i] + "_rawacq.fits"
        with fits.open(C / fn) as h:
            a = h[0].header
            assert a["APERTURE"] == "BOA" and a["OPT_ELEM"] == "MIRRORA"
            log[fn] = {"status": a["ACQSTAT"], "slew": [a["ACQSLEWX"], a["ACQSLEWY"]]}
            if a["ACQSTAT"] == "Success":
                # Fixed detector crops around the acquisition centroids before and after the slew.
                for j in [0, 1]:
                    x, y = [
                        round(a["ACQPREF" + k if j else "ACQCENT" + k]) for k in "XY"
                    ]
                    t = h[1 + j * 3]
                    assert t.header["EXPTIME"] == 52
                    pack[yr + "acq" + str(j)] = t.data[
                        y - 105 : y + 106, x - 105 : x + 106
                    ].astype("i2")
        if p in fuv:
            for k, fn in enumerate(photons(p), 1):
                with fits.open(C / fn) as h:
                    assert h[0].header["FPPOS"] == k
                    t = h[1].data
                    assert len(h["GTI"].data) == 1
                    lo, hi = h["GTI"].data[0]
                    ok = (t["TIME"] >= lo) & (t["TIME"] <= hi) & (t["DQ"] == 0)
                    grid = (abs(t["WAVELENGTH"] - 1550.4) < 0.8) & (
                        abs(t["YFULL"] - 476) < 20
                    )
                    log[fn] = {
                        "grid_events": int(np.sum((t["DQ"][grid] & 4) != 0)),
                        "quality": h[0].header["QUALITY"],
                        "flag": h[1].header["EXPFLAG"],
                        "seconds": h[1].header["EXPTIME"],
                        "events": len(t),
                    }
                    # Count space is for extent diagnostics only. No sensitivity or grid-wire correction.
                    pack[yr + "map" + str(k)] = np.histogram2d(
                        t["YFULL"][ok],
                        t["WAVELENGTH"][ok],
                        bins=[np.arange(452, 501), np.linspace(1542, 1557, 301)],
                    )[0].astype("i2")
    for fn in jifs:
        with fits.open(C / fn) as h:
            t = h[0].header
            rows = [
                {
                    k: r.header[k]
                    for k in [
                        "EXPNAME",
                        "GUIDEACT",
                        "NLOSSES",
                        "RA_AVG",
                        "DEC_AVG",
                        "V2_RMS",
                        "V3_RMS",
                    ]
                }
                for r in h[1:]
            ]
            log[fn] = {"guides": [t["GSD_ID"], t["GSR_ID"]], "frames": rows}
            if fn[7] in "12":
                ids = [r["EXPNAME"][:-1] + "q_x1d.fits" for r in rows]
                hst(ids + [file.replace("_x1d", "_corrtag") for file in ids])
                for file in ids:
                    with fits.open(C / file) as u:
                        n = (
                            str(24 + visits().index(fn[:7]))
                            + "n"
                            + fn[7]
                            + str(u[0].header["FPPOS"])
                        )
                        nuv(n, u[1])
                        pack[n + "sky"] = nmaps(
                            file.replace("_x1d", "_corrtag"), int(fn[7])
                        )
    hst([n + "_drc.fits" for n in CAMERA])
    for n in CAMERA:
        pack[n], log[n] = wfc(n + "_drc.fits")
    pack["monitor"] = standards()
    pack["headers"] = json.dumps(log, sort_keys=True, allow_nan=False)
    return pack


if __name__ == "__main__":
    import argparse

    import numpy as np

    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--write",
        action="store_true",
        help="replace reduced evidence after archive refresh",
    )
    a = ap.parse_args()
    now = load_all()
    if a.write:
        np.savez_compressed("spectra.npz", **now)
    with np.load("spectra.npz") as old:
        assert set(old.files) == set(now)
        for k in now:
            np.testing.assert_array_equal(old[k], now[k], err_msg=k)
    print("Rebuilt", len(now), "arrays and metadata fields.")
