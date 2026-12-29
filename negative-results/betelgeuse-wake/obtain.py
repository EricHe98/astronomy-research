"""Fetch NEWSIPS and STIS spectra. Never access old target spectra in calibration mode."""

import gzip
import hashlib
import io
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests
from astropy.io import fits

C = Path("../../data/cache")
CONE = {
    "tau": (68.98016, 16.5093, 2.5, 29139),
    "gcru": (187.7915, -57.1132, 2.5, 108903),
    "ori": (88.79294, 7.40706, 1.2, 39801),
}
EPOCH = 2459988.29
PERIOD = 2109.0


def query(name, url, params):
    p = C / name
    if not p.exists():
        r = requests.get(url, params=params, timeout=60)
        r.raise_for_status()
        assert b"," in r.content[:100] and not r.content.startswith(b"<")
        p.write_bytes(r.content)
    return p


def meta(key):
    if key in ("hst", "older", "census"):
        f = query(
            "hstbet.csv",
            "https://hst.esac.esa.int/tap-server/tap/sync",
            {
                "request": "doQuery",
                "lang": "adql",
                "format": "csv",
                "query": "select top 6000 * from ivoa.obscore where 1=contains(point('ICRS',s_ra,s_dec),circle('ICRS',88.79294,7.40706,0.025))",
            },
        )
        d = pd.read_csv(f)
        if key == "census":
            return d
        # Includes offset slit pointings, acquisition-independent science products.
        d = d[
            (d.instrument_name == "STIS/NUV-MAMA") & (d.calib_level == 3)
        ].drop_duplicates("obs_id")
        if key == "older":
            # Five o4de entries have no standard extracted spectrum in the public S3 inventory.
            g = d[d.obs_id.str[:4].isin(["o4de", "o6lx"])]
            assert len(g) == 43
            return (
                g[~g.obs_id.isin(["o4de050" + i + "0" for i in "9abcd"])]
                .sort_values("t_min")
                .reset_index(drop=True)
            )
        d = d[
            d.obs_id.str[:4].isin(
                ["odxg", "oe1i", "oedq", "oen7", "oevc", "ofai", "ofgk"]
            )
        ]
        assert (d.t_exptime == 0).sum() == 25
        d = d[d.t_exptime > 0]
        return d.sort_values("t_min").reset_index(drop=True)
    ra, dec, radius, hd = CONE[key]
    f = query(
        "iuemast" if key == "ori" else "iuemeta" + key,
        "https://archive.stsci.edu/iue/search.php",
        {
            "RA": ra,
            "DEC": dec,
            "radius": radius,
            "outputformat": "CSV",
            "action": "Search",
            "max_records": 3000,
        },
    )
    d = pd.read_csv(f, skiprows=[1])
    assert len(d) < 3000
    d = d[
        d["Data ID"].str.startswith("LW")
        & (d.Disp == "HIGH")
        & (d["Target Name"] == f"HD {hd}")
    ].copy()
    d["obs_id"] = d["Data ID"].str.lower()
    d["t_min"] = (
        pd.DatetimeIndex(pd.to_datetime(d["Obs Start Time"])).to_julian_date()
        - 2400000.5
    )
    return d.sort_values("t_min").reset_index(drop=True)


def url(n):
    if n.startswith("o"):
        return f"https://stpubdata.s3.amazonaws.com/hst/public/{n[:4]}/{n}/{n}_x1d.fits"
    return f"https://archive.stsci.edu/pub/iue/data/{n[:3]}/{n[3:5]}000/{n}.mxhi.gz"


def load(n):
    p = C / (n + ".fits")
    if not p.exists():
        u = url(n)
        for j in range(4):
            try:
                r = requests.get(u, timeout=(9, 46))
                r.raise_for_status()
                b = r.content
                if b[:2] == b"\x1f\x8b":
                    b = gzip.decompress(b)
                assert b.startswith(b"SIMPLE") and len(b) % 2880 == 0
                with fits.open(io.BytesIO(b)) as h:
                    assert len(h) > 1 and len(h[1].data) > 0
                p.write_bytes(b)
                break
            except Exception:
                if j == 3:
                    raise
                time.sleep(j + 1)
    return p


def census():
    """Retrospective coverage check. No samples enter the frozen comparison."""
    d = meta("census")
    hrs = d[
        (d.instrument_name == "HRS/2")
        & (d.calib_level == 2)
        & d.t_min.between(49718, 50082)
    ]
    print("1995 GHRS", sorted(hrs.obs_id.unique()))
    assert hrs.obs_id.nunique() == 4
    stis = d[
        (d.instrument_name == "STIS/NUV-MAMA")
        & (d.calib_level == 3)
        & d.obs_id.str.startswith("obkk")
        & (d.t_exptime > 0)
    ]
    assert stis.obs_id.nunique() == 14
    wide = []
    for n in sorted(stis.obs_id.unique()):
        with fits.open(load(n)) as h:
            header = h[0].header
            wave = h[1].data["WAVELENGTH"]
            assert header["POSTARG1"] == header["POSTARG2"] == 0
            print(n, header["OPT_ELEM"], header["APERTURE"], wave.min(), wave.max())
            if wave.min() < 2693 and wave.max() > 2797:
                wide.append(n)
    assert wide == ["obkk72020", "obkk73010", "obkk74010"]


def fetch(n):
    try:
        return n, hashlib.sha256(load(n).read_bytes()).hexdigest()
    except (requests.RequestException, OSError, AssertionError, EOFError) as e:
        print("Failed", n, str(e)[:190], flush=True)
        return n, ""


def gather(key):
    d = meta(key)
    assert d.obs_id.is_unique
    assert len(d) == {"hst": 209, "older": 38, "tau": 105, "gcru": 46, "ori": 311}[key]
    with ThreadPoolExecutor(5) as pool:
        records = dict(pool.map(fetch, d.obs_id))
    d["raw_sha256"] = d.obs_id.map(records)
    print(key, len(d), (d.raw_sha256 != "").sum(), flush=True)
    d.to_csv(C / f"objects-{key}.csv", index=False)
    assert d.raw_sha256.str.len().eq(64).all()


if __name__ == "__main__":
    C.mkdir(exist_ok=True, parents=True)
    if sys.argv[1] == "census":
        census()
        sys.exit(0)
    keys = {"calibrate": ["hst", "tau", "gcru"], "history": ["older", "ori"]}[
        sys.argv[1]
    ]
    for key in keys:
        gather(key)
