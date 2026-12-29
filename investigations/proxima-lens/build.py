"""Build the compact evidence from public observations. No network on verify path."""

import hashlib


import numpy as np
import pandas as pd

from astropy.io import fits
from obtain import C, ASSOC, members, tap, FIELD, images
from reduce import batch, extract
from scans import compact
from plates import calibrate, load, S1, S2, LENS, short_stars
from motion import visits
from halo import test, illustration
import requests

ESO = "select dp_id,prog_id,object,mjd_obs,dp_type,det_dit,det_ndit from dbo.raw where instrument='SPHERE' and mjd_obs between 57000 and 57980 and ra between 217.31 and 217.51 and dec between -62.73 and -62.61 order by mjd_obs"
LIBS = [
    "https://www.stsci.edu/files/live/sites/www/files/home/hst/instrumentation/wfc3/data-analysis/psf/_documents/PSFSTD_WFC3UV_F555W.fits",
    "https://www.stsci.edu/~jayander/HST1PASS/LIB/GDCs/STDGDCs/WFC3UV/STDGDC_WFC3UV_F555W.fits",
]


def ancillary():
    C.mkdir(exist_ok=True, parents=True)
    for url in LIBS:
        f = C / url.split("/")[-1]
        if not f.exists():
            z = requests.get(url, timeout=(30, 600))
            z.raise_for_status()
            assert z.content[:6] == b"SIMPLE" and len(z.content) % 2880 == 0
            f.write_bytes(z.content)
    f = C / "epochs.csv"
    if not f.exists():
        z = requests.get(
            "https://archive.eso.org/tap_obs/sync",
            params={
                "REQUEST": "doQuery",
                "LANG": "ADQL",
                "FORMAT": "csv",
                "QUERY": ESO,
            },
            timeout=100,
        )
        z.raise_for_status()
        assert z.text.startswith("dp_id")
        f.write_bytes(z.content)


def record(d):
    # No pickle or float coercion of catalogue IDs.
    return np.rec.fromarrays(
        [
            (
                d[col].to_numpy()
                if d[col].dtype.kind in "fiub"
                else np.asarray(d[col].astype(str).tolist(), dtype=str)
            )
            for col in d
        ],
        names=list(d),
    )


def halo_summary(h):
    # Retain rejected transfers in the counts. The repeated noise unit is a halo visit.
    h["visit"] = h.frame.str[:6]
    h["keep"] = (
        (h.bad == 0) & (h.q < 0.2) & (h.sig < 0.045) & (h.flux > 1000) & (h.sat == 0)
    )
    out = []
    for keys, g in h.groupby(["event", "visit", "model", "step", "actual"]):
        a = g[g.keep]
        out.append(
            [
                *keys,
                len(g),
                len(a),
                g.sat.sum(),
                a.along.median(),
                a.across.median(),
                a.frame.nunique(),
            ]
        )
    return pd.DataFrame(
        out,
        columns="event visit model step actual n used saturated along across frames".split(),
    )


def provenance():
    rows = []
    for a in ASSOC:
        for n in members(a):
            p = C / (n + "_flc.fits")
            h = fits.getheader(p)
            rows.append(
                [
                    a,
                    n,
                    h["EXPSTART"],
                    h["EXPTIME"],
                    hashlib.sha256(p.read_bytes()).hexdigest(),
                ]
            )
    return pd.DataFrame(rows, columns="association frame mjd exp sha256".split())


def build(refresh=True):
    # All input directories are in ignored cache. Derived CSVs are regenerated here.
    images()
    ancillary()
    for style in ["epsf", "plane", "flat"]:
        batch(style != "flat", False, style == "epsf", refresh=refresh)
    batch(True, False, True, refresh=refresh, stationary=True)
    raw = load()
    folder = C / "short"
    folder.mkdir(exist_ok=True)
    for f in sorted(C.glob("*_flc.fits")):
        dst = folder / (f.name[:9] + ".csv")
        if fits.getval(f, "EXPTIME") < 1 and (refresh or not dst.exists()):
            extract(f, emp=False).to_csv(dst, index=False)
    short = load("short")
    assert short.frame.nunique() == 57
    # Retain all eligible reference inputs plus each lens row, including flagged cores.
    usable = short_stars(short)
    short = short[short.index.isin(usable.index) | (short.source_id == LENS)]
    base = calibrate(raw)
    print(len(base), base.frame.nunique(), flush=True)
    manifest = provenance()
    assert set(manifest[manifest.exp >= 30].frame) == set(base.frame)
    h = test(base)
    h.to_csv(C / "halo.csv", index=False)
    variants = []
    for style, kind in [
        ("epsf", "gdcquad"),
        ("epsf", "wcs"),
        ("epsf", "wcsquad"),
        ("plane", "gdc"),
        ("flat", "gdc"),
        ("stationary", "gdc"),
    ]:
        v = visits(calibrate(load(style), kind))
        v = v[v.source_id.isin([S1, S2])].copy()
        v["case"] = style + "_" + kind
        variants.append(v)
    e = pd.read_csv(C / "epochs.csv")
    e = e[
        (e.dp_type.isin(["OBJECT", "OBJECT,CENTER"]))
        & e.object.str.contains("PROXIMA|HIP_70890", case=False, na=False)
    ]
    r = tap(FIELD).set_index("source_id").loc[[LENS, S2, S1]].reset_index()
    trimmed = raw[
        "source_id frame mjd roll exptime gx gy flux bad sig q dist neighbor E N sep phot_g_mean_mag ruwe ipd_frac_multi_peak pmra pmdec parallax parallax_error pe pn bp_rp x y".split()
    ]
    # Store raw plate inputs for all usable and rejected matches, not duplicate pixel arrays.
    arrays = dict(
        **illustration(base),
        centres=record(trimmed),
        short=record(short[trimmed.columns]),
        manifest=record(manifest),
        halo=record(halo_summary(h)),
        variants=record(pd.concat(variants)),
        gaia=record(compact()),
        stars=record(r),
        eso=record(e),
        lib_sha256=np.array(
            [
                hashlib.sha256((C / u.split("/")[-1]).read_bytes()).hexdigest()
                for u in LIBS
            ]
        )
    )
    np.savez_compressed(C / "positions.npz", **arrays)
    print("Review", C / "positions.npz", flush=True)


if __name__ == "__main__":
    build()
