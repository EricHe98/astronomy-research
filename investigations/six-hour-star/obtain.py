"""Public TESS data. Keep unprocessed mission files in the ignored cache only."""

from pathlib import Path
import zipfile, io, requests, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from astropy.io import fits
from astropy.time import Time
import pandas as pd
import hashlib, gzip
from model import F, phi, away, scrub, chunks
from timing import strongest, segments, synthetic, wave, ls

HERE = Path(__file__).resolve().parent
C = HERE.parents[1] / "data/cache/six-hour-star"
DEV = [1, 2, 28, 67, 68]
RES = [94, 95, 96]
RA, DEC = 14.86076618, -72.16497982
SPOC = """2019198215352 14 150
2019226182529 15 151
2019253231442 16 152
2019279210107 17 161
2019306063752 18 162
2019331140908 19 164
2019357164649 20 165
2020049080258 22 174
2020078014623 23 177
2020106103520 24 180
2020133194932 25 182
2020160202036 26 188"""


def download(key, url, params, validate, unzip=False):
    C.mkdir(exist_ok=True, parents=True)
    f = C / key
    if not f.exists():
        for j in range(5):
            try:
                r = requests.get(url, params=params, timeout=(15, 100))
                r.raise_for_status()
                b = r.content
                if unzip:
                    with zipfile.ZipFile(io.BytesIO(b)) as z:
                        (name,) = [
                            n for n in z.namelist() if n.lower().endswith(".fits")
                        ]
                        b = z.read(name)
                validate(b)
                f.write_bytes(b)
                print(key, len(b), flush=True)
                break
            except Exception as exc:
                print(key, str(exc)[:150], flush=True)
                if j == 4:
                    raise
                time.sleep(1 + j)
    return validate(f.read_bytes())


def spoc(row):
    stamp, s, release = map(int, row.split())
    target = 160582982
    name = f"tess{stamp}-s{s:04d}-{target:016d}-{release:04d}-s_lc.fits"
    path = f"s{s:04d}/0000/0001/6058/2982/" + name

    def check(b):
        with fits.open(io.BytesIO(b)) as h:
            assert (
                h[0].header["TICID"] == target
                and h[0].header["SECTOR"] == s
                and h[1].header["TIMESYS"] == "TDB"
            )
            d = h[1].data
            t = d["TIME"]
            f = d["PDCSAP_FLUX"].astype(float)
            g = (d["QUALITY"] == 0) & np.isfinite(t + f) & (f > 0)
            assert g.sum() > 5000
            return np.c_[t[g], (f[g] / np.median(f[g]) - 1) * 1000]

    return download(
        name, "https://archive.stsci.edu/missions/tess/tid/" + path, {}, check
    )


def benchmark():
    with ThreadPoolExecutor(4) as pool:
        d = np.vstack(list(pool.map(spoc, SPOC.splitlines())))
    assert np.all(np.diff(d[:, 0]) > 0)
    np.save(C / "benchmark.npy", d)
    return d


def cut(s):
    def check(b):
        with fits.open(io.BytesIO(b)) as h:
            d = h[1].data
            assert h[0].header["SECTOR"] == s and h[1].header["TIMESYS"] == "TDB"
            assert d["FLUX"].shape[1:] == (13, 13)
            return len(d)

    return download(
        f"s{s}.fits",
        "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
        dict(ra=RA, dec=DEC, x=13, y=13, units="px", sector=s),
        check,
        True,
    )


def fetch(sectors):
    with ThreadPoolExecutor(3) as pool:
        print(list(pool.map(cut, sectors)))


def frame(s):
    from astropy.coordinates import get_body_barycentric, SkyCoord
    from astropy.wcs import WCS
    from astropy.constants import c
    import astropy.units as u

    with fits.open(C / f"s{s}.fits") as h:
        d = h[1].data
        x, y = WCS(h[2].header).world_to_pixel_values(RA, DEC)
        assert np.hypot(x - 6.5, y - 6.5) < 1
        j, i = np.indices((13, 13))
        r = np.hypot(i - x, j - y)
        t = d["TIME"] - d["TIMECORR"]
        X = d["FLUX"].astype(float)
        m = np.isfinite(t) & (d["QUALITY"] == 0) & np.isfinite(X).all(axis=(1, 2))
        X = X[m]
        t = t[m]
        mid = np.median(X, axis=0)
        if mid[r < 1].max() < 50:
            print("No illuminated central pixels", s, len(X), mid[r < 1].max())
            return
        # Approximate the spacecraft by the geocentre after undoing the CCD-centre correction.
        jd = Time(2457000.0, t, format="jd", scale="tdb")
        vec = SkyCoord(RA * u.deg, DEC * u.deg).cartesian.xyz.value
        delay = (
            vec @ get_body_barycentric("earth", jd).xyz.to_value(u.km)
        ) / c.to_value(u.km / u.s)
        t = t + delay / 86400
        sky = (r > 3) & (mid < np.percentile(mid, 40))
        b = np.median(X[:, sky], axis=1)
        X -= b[:, None, None]
        im = np.median(X, axis=0)
        ii = X[:, r < 1.05].sum(axis=1)
        if len(ii) == 0 or np.median(ii) <= 0:
            raise ValueError(s)
        g = (ii > np.median(ii) * 0.55) & (ii < np.median(ii) * 1.45)
        print(
            s,
            len(d),
            m.sum(),
            g.sum(),
            t[g][[0, -1]],
            round(float(x), 2),
            round(float(y), 2),
            np.round(np.percentile(ii[g], [1, 50, 99]), 2),
            np.percentile((delay - d["TIMECORR"][m] * 86400)[g], [0, 100]),
        )
        return t[g], X[g], r, float(x), float(y)


def spatial(t, X, r):
    # Work with the unfiltered cuts directly. Project each pixel on the wave
    # measured in the central aperture and compare with the eclipse difference.
    Y = X.reshape(len(t), -1)
    m = away(t)
    pieces = []
    for k in chunks(t, 1.2):
        z = k[m[k]]
        if np.ptp(t[k]) < 0.6 or len(z) < 20 or np.ptp(t[z]) < 0.6:
            continue
        Z = np.vander(t[z] - t[z].mean(), 4)
        a = np.column_stack([Y[z], wave(t[z], F / 2, 6)])
        pieces.append(a - Z @ ls(Z, a))
    a = np.vstack(pieces)
    b = ls(a[:, -12:], a[:, :-12])
    g = b[:, r.flatten() < 1.05].sum(axis=1)
    V = (b[1] * g[1] + b[7] * g[7]) / np.hypot(g[1], g[7])
    e = []
    for center in [0, 0.36]:
        u = (phi(t - 0.25) - center + 0.5) % 1 - 0.5
        e.append(
            np.median(Y[(abs(u) > 0.066) & (abs(u) < 0.11)], axis=0)
            - np.median(Y[abs(u) < 0.016], axis=0)
        )
    return np.array([np.mean(e, axis=0), V]).reshape(2, 13, 13)


def extract(sectors):
    out = []
    maps = []
    centers = []
    for s in sectors:
        cut(s)
        z = frame(s)
        if z is None:
            assert s == 2
            continue
        t, X, r, x, y = z
        flux = np.array([X[:, r < ap].sum(axis=1) for ap in [1.05, 1.8, 2.5]]).T
        data = np.c_[t, t * 0 + s, flux]
        out.append(data)
        k = np.isin(t, scrub(data)[:, 0])
        maps.append(spatial(t[k], X[k], r))
        centers.append([s, x, y])
        # Digest the science values used, independent of FITS packaging.
        print(
            "TESS digest", s, hashlib.sha256(data.astype("<f8").tobytes()).hexdigest()
        )
    return dict(tess=np.vstack(out), maps=np.array(maps), centers=np.array(centers))


TARGET = "4690516883290136832"


def gaia(b):
    if b.startswith(b"PK"):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            items = [z.read(n) for n in z.namelist() if n.endswith((".csv", ".csv.gz"))]
    else:
        items = [b]
    d = pd.concat(
        [
            pd.read_csv(
                io.BytesIO(gzip.decompress(a) if a.startswith(b"\x1f\x8b") else a),
                dtype={"source_id": str, "transit_id": str},
            )
            for a in items
        ],
        ignore_index=True,
    )
    assert set(d.source_id) == {TARGET} and d.transit_id.is_unique
    return d


def gd():
    return download(
        "gphot.zip",
        "https://gea.esac.esa.int/data-server/data",
        dict(
            RETRIEVAL_TYPE="EPOCH_PHOTOMETRY",
            ID=TARGET,
            RELEASE="Gaia DR4",
            FORMAT="csv",
            DATA_STRUCTURE="DATAMODEL_GAIA",
            VALID_DATA="false",
        ),
        gaia,
    )


def ground(key):
    params = dict(band="all", cols="lean", rows="all", aperture="default", format="csv")
    if key == "sub_ref":
        params.update(product="sub_ref")

    def check(b):
        d = pd.read_csv(io.BytesIO(b), comment="#")
        if key == "sub_ref":
            assert d.source_id.eq(93478583).all() and d.image.is_unique
            a = d[
                (d.bjd <= 2461400.614526)
                & (d.native_quality == 0)
                & (d.good_image == 1)
                & (d.band == "g")
            ].sort_values("bjd")
            t = a.bjd.values - 2457000
            return np.c_[
                t,
                a.flux_mjy.values,
                a.flux_err_mjy.values,
                np.unique(a.camera, return_inverse=True)[1],
                np.unique(a.reference_id, return_inverse=True)[1],
            ]
        assert b'"star_id":93478583' in b
        a = d[
            (d.bjd <= 2461362.480364) & (d.band == "g") & (d.quality == 0)
        ].sort_values("bjd")
        return np.c_[
            a.bjd - 2457000,
            a.flux,
            a.flux_err,
            np.unique(a.camera, return_inverse=True)[1],
            a.detected,
        ]

    return download(
        key + ".csv",
        "https://asassn-v3.ifa.hawaii.edu/v3/stars/93478583/lc",
        params,
        check,
    )


def build():
    data = extract(DEV + RES)
    g = gd().sort_values("g_obs_time")
    t = Time(2455197.5, g.g_obs_time.values, format="jd", scale="tcb").tdb.jd - 2457000
    data["gaia"] = np.c_[t, g.g_flux]
    for name in ["sub_ref", "lean"]:
        data[name] = ground(name)
    t, y = benchmark().T
    f = strongest(t, y, 4, 70)
    data["blind"] = np.array([f, len(t)])
    data["delays"] = segments(t, y, f)
    data["injected"] = synthetic(t)
    dest = C / "photometry.npz"
    np.savez_compressed(dest, **data)
    ref = HERE / "photometry.npz"
    if ref.exists():
        with np.load(ref, allow_pickle=False) as old:
            assert set(old.files) == set(data)
            for key, val in data.items():
                np.testing.assert_allclose(
                    val, old[key], atol=2e-7, rtol=2e-8, err_msg=key
                )
        print("Reconstructed the snapshot")
    print("Rebuilt", dest)


if __name__ == "__main__":
    build()
