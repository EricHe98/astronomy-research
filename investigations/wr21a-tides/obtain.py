"""Retrieve public photometry for the WR 21a harmonic test."""

import hashlib
import io
import time
import zipfile
from pathlib import Path

import numpy as np

C = Path("../../data/cache/wr21a")
RA, DEC = 156.485427, -57.812089
NEIGHBOR = (156.50072171815745, -57.82691602243671)  # Gaia DR4 5351703184123939712
EARLY = (9, 10, 36, 37)
LATE = (63, 64, 90, 99)
KQ = {8: "2011073133259", 9: "2011177032512", 10: "2011271113734", 11: "2012004120508"}


def get(name, url, args, magic):
    import requests

    C.mkdir(parents=True, exist_ok=True)
    p = C / name
    if not p.exists():
        for i in range(4):
            try:
                r = requests.get(url, params=args, timeout=(20, 180))
                r.raise_for_status()
                assert r.content.startswith(magic), r.content[:100]
                if magic == b"PK":
                    with zipfile.ZipFile(io.BytesIO(r.content)) as z:
                        assert z.testzip() is None
                p.write_bytes(r.content)
                break
            except (requests.RequestException, AssertionError, zipfile.BadZipFile) as e:
                print(name, str(e)[:120], flush=True)
                if i == 3:
                    raise
                time.sleep(2 ** (i + 1))
    return p


def grab(key):
    if key[0] == "K":
        q = int(key[1:])
        name = f"kplr008164262-{KQ[q]}_llc.fits"
        return get(
            name,
            "https://mast.stsci.edu/api/v0.1/Download/file/",
            {
                "uri": "mast:Kepler/url/missions/kepler/lightcurves/0081/008164262/"
                + name
            },
            b"SIMPLE",
        )
    s = int(key[1:])
    return get(
        f"s{s}.zip",
        "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
        {"ra": RA, "dec": DEC, "sector": s, "x": 15, "y": 15, "units": "px"},
        b"PK",
    )


def download(keys):
    from concurrent.futures import ThreadPoolExecutor, as_completed

    with ThreadPoolExecutor(max_workers=3) as pool:
        jobs = {pool.submit(grab, k): k for k in keys}
        errors = []
        for job in as_completed(jobs):
            if job.exception():
                errors.append((jobs[job], str(job.exception())[:120]))
            else:
                print(jobs[job], job.result().stat().st_size, flush=True)
        if errors:
            raise RuntimeError(errors)


def digest(*arrays):
    h = hashlib.sha256()
    for z in arrays:
        a = np.array(z, dtype="<f8")
        a[np.isnan(a)] = np.nan
        h.update(str(a.shape).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def kepler(q):
    from astropy.io import fits

    p = grab(f"K{q}")
    with fits.open(p, memmap=False) as h:
        assert h[0].header["KEPLERID"] == 8164262 and h[0].header["QUARTER"] == q
        assert h[1].header["BJDREFI"] == 2454833 and h[1].header["TIMESYS"] == "TDB"
        d = h[1].data
        t, y, e = d["TIME"], d["PDCSAP_FLUX"], d["SAP_QUALITY"]
        ok = (e == 0) & np.isfinite(t + y) & (y > 0)
        x = np.stack(
            (
                t[ok] + 2454833 - 2455668.7898,
                1e3 * (y[ok].astype(float) / np.median(y[ok]) - 1),
            )
        )
        return x, (
            f"K{q}",
            p.name,
            digest(t, y, e),
            len(e),
            ok.sum(),
            x.shape[1],
            0.0,
            0.0,
            0.0,
            0.0,
        )


def pixels(s):
    import warnings

    from astropy.coordinates import SkyCoord, get_body_barycentric
    from astropy.io import fits
    from astropy.time import Time
    from astropy.wcs import WCS

    with zipfile.ZipFile(grab(f"S{s}")) as z:
        (name,) = [p for p in z.namelist() if p.endswith(".fits")]
        with fits.open(io.BytesIO(z.read(name)), memmap=False) as h:
            a, b = h[0].header, h[1].header
            assert (
                a["SECTOR"] == s and b["BJDREFI"] == 2457000 and b["TIMESYS"] == "TDB"
            )
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                (x, y), (nx, ny) = WCS(h[2].header).all_world2pix([[RA, DEC], NEIGHBOR], 0)
            assert max(abs(x - 7), abs(y - 7)) < 1.1
            d = h[1].data
            t, tc, q, flux = (d[k] for k in ("TIME", "TIMECORR", "QUALITY", "FLUX"))
            sha = digest(t, tc, q, flux)
            ok = (q == 0) & np.isfinite(t + tc) & np.isfinite(flux).all((1, 2))
            raw = t[ok].astype(float) - tc[ok]
            earth = get_body_barycentric(
                "earth", Time(raw + 2457000, format="jd", scale="tdb")
            )
            corr = earth.xyz.value.T @ SkyCoord(RA, DEC, unit="deg").cartesian.xyz.value
            time = raw + corr * 499.004784 / 86400
            # Bin the calibrated image per half hour, before any fit to the orbit.
            g = np.rint((raw - raw[0]) / b["TIMEDEL"]).astype(int) // round(
                1 / 48 / b["TIMEDEL"]
            )
            _groups, starts, cnt = np.unique(g, return_index=True, return_counts=True)
            assert np.all(np.diff(g) >= 0)
            im = (
                np.add.reduceat(flux[ok].astype(float), starts, axis=0)
                / cnt[:, None, None]
            )
            times = np.add.reduceat(time, starts) / cnt
            return (
                times,
                im,
                x,
                y,
                (f"S{s}", name, sha, len(q), ok.sum(), len(cnt), x, y, nx, ny),
            )


def extract(s):
    t, im, x, y, row = pixels(s)
    yy, xx = np.indices((15, 15))
    r = np.hypot(xx - x, yy - y)
    a = im.reshape(len(t), -1)
    dark = np.argsort(np.median(a, axis=0))[:50]
    sky = np.median(a[:, dark], axis=1)
    b = im - sky[:, None, None]
    bright = np.median(im, axis=0)
    jy, jx = np.unravel_index(
        np.argmax(np.where((r > 2) & (r < 4.5), bright, -np.inf)), r.shape
    )
    aperture = (abs(xx - x) < 1) & (abs(yy - y) < 1)
    assert aperture.sum() == 4

    def extract_flux(w):
        f = (b * w).sum((1, 2))
        return 1e3 * (f / np.median(f) - 1)

    # Store light at the target and bright neighbor, plus a small difference-image cube.
    weights = [
        np.exp(-0.5 * (r / 0.65) ** 2),
        aperture,
        np.exp(-0.5 * ((xx - jx) ** 2 + (yy - jy) ** 2) / 0.65**2),
    ]
    flux = [extract_flux(w) for w in weights]
    external = a[:, dark]
    u, _sv, _ = np.linalg.svd(external - np.mean(external, 0), full_matrices=False)
    for j in range(3):
        if u[np.argmax(abs(u[:, j])), j] < 0:
            u[:, j] *= -1
    return np.vstack([t, *flux, sky, u[:, :3].T]), b[:, 4:12, 3:12].astype("<f4"), row


def pack(early):
    out = {}
    rows = []
    for q in KQ:
        out[f"K{q}"], row = kepler(q)
        rows.append(row)
    for s in EARLY if early else EARLY + LATE:
        out[f"S{s}"], out[f"I{s}"], row = extract(s)
        rows.append(row)
    return out, rows


def ground():
    import pandas as pd

    out = {}
    for tag, id in [("star", 105595722), ("neighbor", 105595686)]:
        p = get(
            tag + ".csv",
            f"https://asassn-v3.ifa.hawaii.edu/v3/stars/{id}/lc",
            {
                "band": "all",
                "cols": "lean",
                "rows": "all",
                "aperture": "default",
                "format": "csv",
            },
            b"# ",
        )
        assert f'"star_id":{id}' in p.read_text(encoding="utf8")
        d = pd.read_csv(p, comment="#")
        assert not d.duplicated(["camera", "image_num"]).any()
        out[tag] = d
    p = get(
        "gaia.csv",
        "https://gea.esac.esa.int/data-server/data",
        {
            "RETRIEVAL_TYPE": "EPOCH_PHOTOMETRY",
            "ID": "5351703390282380800",
            "RELEASE": "Gaia DR4",
            "DATA_STRUCTURE": "DATAMODEL_GAIA",
            "FORMAT": "csv",
            "VALID_DATA": "true",
        },
        b"solution_id",
    )
    ga = pd.read_csv(p)
    assert ga.source_id.eq(5351703390282380800).all()
    out["gaia"] = ga
    return out


def nightly(early_wave=None):
    # Current ASAS-SN exports can grow. Pin the last BJD and row counts.
    import pandas as pd

    data = ground()
    ans = {}
    for name, tag in (("star", ""), ("neighbor", "field_")):
        d = data[name].rename(
            columns={
                "native_quality": "quality",
                "flux_mjy": "flux",
                "flux_err_mjy": "flux_err",
            }
        )
        d = d[d.bjd <= 2461402.6].copy()
        assert d.groupby("band").size().to_dict() == {"V": 764, "g": 5327}
        ok = d[d.quality == 0].copy()
        ok["day"] = np.floor(ok.bjd)
        for band, a in ok.groupby("band"):
            r = a.groupby(["camera", "day"])[["bjd", "flux"]].mean().reset_index()
            ans[tag + band] = np.vstack(
                (
                    r.bjd - 2457000,
                    1e3 * (r.flux / r.flux.median() - 1),
                    pd.factorize(r.camera, sort=True)[0],
                )
            )
            print(tag + band, len(a), len(r))
            if tag == "" and early_wave is not None:
                from control import observations, scores
                from modes import P

                raw = np.vstack((a.bjd - 2457000, 1e3 * (a.flux / a.flux.median() - 1),
                                 pd.factorize(a.camera, sort=True)[0]))
                result = scores(observations(raw), early_wave[None, :], [27/P])[0]
                print(band, "individual exposure fit (ppt, phase, signed, year SE)", result)
                expected = 2.186 if band == "g" else 1.166
                np.testing.assert_allclose(result[0, 2], expected, atol=.001)
    ga = data["gaia"]
    for label in ("g", "bp", "rp"):
        f = ga.dropna(subset=[label + "_obs_time", label + "_mag"])
        t = f[label + "_obs_time"].to_numpy() - 1802.5
        # Gaia times TCB relative to JD 2455197.5. Convert to TDB.
        from astropy.time import Time

        t = Time(t + 2457000, format="jd", scale="tcb").tdb.jd - 2457000
        mag = f[label + "_mag"]
        ans[label.upper()] = np.vstack(
            (t, 1e3 * (10 ** (-0.4 * (mag - mag.median())) - 1), t * 0)
        )
    return ans


def field():
    import pandas as pd
    from astropy.time import Time

    query = f"""SELECT source_id,ra,dec,phot_g_mean_mag,phot_rp_mean_mag,bp_rp
        FROM gaiadr4.gaia_source WHERE 1=contains(point('ICRS',ra,dec),
        circle('ICRS',{RA},{DEC},0.045)) AND phot_g_mean_mag <18
        ORDER BY phot_rp_mean_mag ASC"""
    p = get(
        "gaiaField71.txt",
        "https://gea.esac.esa.int/tap-server/tap/sync",
        {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query},
        b"source_id",
    )
    d = pd.read_csv(p)
    d["sep"] = 3600 * np.hypot((d.ra - RA) * np.cos(np.deg2rad(DEC)), d.dec - DEC)
    d = d[(d.sep < 42) | (d.phot_rp_mean_mag < 13)].sort_values("sep")
    assert len(d) == 28 and d.source_id.iloc[0] == 5351703390282380800
    point = d.loc[d.source_id == 5351703184123939712, ["ra", "dec"]]
    np.testing.assert_allclose(point.to_numpy(), [NEIGHBOR], atol=1e-5, rtol=0)
    out = {}
    for sid in d.source_id.iloc[1:]:
        path = get(
            f"field-{sid}.csv",
            "https://gea.esac.esa.int/data-server/data",
            {
                "RETRIEVAL_TYPE": "EPOCH_PHOTOMETRY",
                "ID": str(sid),
                "RELEASE": "Gaia DR4",
                "DATA_STRUCTURE": "DATAMODEL_GAIA",
                "FORMAT": "csv",
                "VALID_DATA": "true",
            },
            b"solution_id",
        )
        v = pd.read_csv(path).dropna(subset=["g_obs_time", "g_mag"])
        assert len(v) > 30 and v.source_id.eq(sid).all()
        t = (
            Time(v.g_obs_time.to_numpy() + 2455197.5, format="jd", scale="tcb").tdb.jd
            - 2457000
        )
        out[str(sid)] = np.vstack(
            [t, 1e3 * (10 ** (-0.4 * (v.g_mag - v.g_mag.median())) - 1), t * 0]
        )
    out["stars"] = d.source_id.to_numpy(dtype=np.int64)
    out["catalog"] = d[["sep", "phot_g_mean_mag", "phot_rp_mean_mag"]].to_numpy()
    return out


def assemble():
    from control import spatial
    from modes import train

    base, rows = pack(False)
    w = train([base[f"S{s}"] for s in EARLY])[7]
    for s in EARLY + LATE:
        base[f"D{s}"] = spatial(base[f"S{s}"], base.pop(f"I{s}"), w)
    base.update(nightly(w))
    base.update(field())
    return base, rows


def release(write=False):
    import csv

    d, rows = assemble()
    hdr = ["visit", "product", "science_sha256", "raw", "used", "bins", "x", "y", "nx", "ny"]
    if write:
        np.savez_compressed("light.npz", **d)
        with open("visits.csv", "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([hdr] + rows)
    with np.load("light.npz", allow_pickle=False) as a:
        assert set(d) == set(a)
        for k in a:
            np.testing.assert_allclose(a[k], d[k], atol=2.0e-6, rtol=1e-9, err_msg=k)
    with open("visits.csv", newline="") as f:
        fields, *expected = csv.reader(f)
    assert fields == hdr
    for got, want in zip(rows, expected, strict=True):
        # Ignore generated TESSCut file names, but require identical science arrays.
        assert got[0] == want[0] and list(map(str, got[2:6])) == want[2:6]
        np.testing.assert_allclose(
            got[6:], np.asarray(want[6:], float), rtol=0, atol=1e-6
        )
    print("Rebuilt photometry, spatial maps, field and science-array digests agree.")


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument(
        "--write", action="store_true", help="Replace the local offline inputs"
    )
    release(p.parse_args().write)
