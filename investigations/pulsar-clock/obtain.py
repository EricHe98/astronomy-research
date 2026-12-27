"""Build the compact Gaia and TESS inputs. The public archive cache is optional."""

import hashlib
import io
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.time import Time

C = Path(__file__).resolve().parents[2] / "data/cache/pulsar-clock"
C.mkdir(exist_ok=True, parents=True)
STAR = "6712706405280342784"
BENCH = "6050296829033196032"
RA, DEC = 288.05705337, -44.17924363
ESA = "https://gea.esac.esa.int/"


def get(file, url, args, magic):
    p = C / file
    if not p.exists():
        for j in range(5):
            try:
                r = requests.request(
                    "POST" if j % 2 else "GET",
                    url,
                    **({"data": args} if j % 2 else {"params": args}),
                    timeout=(25, 240),
                )
                if r.status_code == 400:
                    raise RuntimeError(r.text[-550:])
                r.raise_for_status()
                if not r.content.startswith(magic):
                    raise ValueError(r.content[:140])
                p.write_bytes(r.content)
                break
            except (requests.RequestException, ValueError):
                if j == 4:
                    raise
                time.sleep(2 ** (j + 1))
    return p


def controls():
    q = f"""select top 24 source_id,ra,dec,phot_g_mean_mag,distance(point('ICRS',ra,dec),point('ICRS',{RA},{DEC})) as sep from gaiadr4.gaia_source
 where 1=contains(point('ICRS',ra,dec),circle('ICRS',{RA},{DEC},0.25))
 and phot_g_mean_mag between 16.8 and 17.4 and source_id<>{STAR}
 order by sep"""
    return pd.read_csv(
        get(
            "field.csv",
            ESA + "tap-server/tap/sync",
            dict(REQUEST="doQuery", FORMAT="csv", LANG="ADQL", QUERY=q),
            b"source_id",
        ),
        dtype=str,
    )


def read(ids):
    p = get(
        "af-" + ids[0] + ".csv",
        ESA + "data-server/data",
        dict(
            RETRIEVAL_TYPE="EPOCH_PHOTOMETRY_CCD",
            ID=",".join(ids),
            RELEASE="Gaia DR4",
            DATA_STRUCTURE="DATAMODEL_GAIA",
            FORMAT="csv",
            VALID_DATA="false",
        ),
        b"solution_id",
    )
    d = pd.read_csv(p, dtype=str)
    assert set(ids) == set(d.source_id) and not d.duplicated(["source_id", "transit_id"]).any()
    return d


def reduce(d):
    def array(series, n=9):
        return np.array(
            [
                np.fromstring(s[1:-1].replace("null", "nan"), sep=",")[:n]
                if isinstance(s, str)
                else np.full(n, np.nan)
                for s in series
            ]
        )

    t, f, e = map(array, [d.af_obs_time, d.af_flux, d.af_flux_error])
    flags = array(d.phot_ccd_proc_flags, 10)[:, 1:]
    good = np.isfinite(t + f + e) & (e > 0) & (t > 1500) & (t < 4000) & np.isin(flags, [0, 128])
    z = np.where(good, t, np.nan)
    date = np.full(t.shape, np.nan)
    date[good] = Time(55197.0, z[good], format="mjd", scale="tcb").tdb.mjd
    return dict(
        id=d.source_id.to_numpy(dtype="U20"),
        transit=d.transit_id.to_numpy(dtype="U22"),
        t=date,
        f=np.where(good, f, np.nan),
        flags=flags,
    )


def gaia(science=False):
    ids = controls().source_id.tolist()
    assert len(ids) == 24
    sets = [read([BENCH])]
    for j in range(0, 24, 4):
        sets.append(read(ids[j : j + 4]))
    if science:
        sets.append(read([STAR]))
    a = reduce(pd.concat(sets, ignore_index=True).sort_values(["source_id", "transit_id"]))
    np.savez_compressed("gaia.npz" if science else C / "standards.npz", **a)
    for i in np.unique(a["id"]):
        n = np.isfinite(a["t"][a["id"] == i]).sum(1)
        print(i, len(n), sum(n >= 5))


SPOC = "tess2026137223500-s0104-0000000061510984-0306-s_lc.fits"
SECTORS = (13, 27, 67, 94, 104)


def cut(s):
    import zipfile

    from astropy.io import fits

    p = get(
        f"cut{s}.zip",
        "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
        dict(ra=RA, dec=DEC, sector=s, x=11, y=11, units="px"),
        b"PK",
    )
    with zipfile.ZipFile(p) as z:
        (name,) = [name for name in z.namelist() if name.endswith(".fits")]
        return fits.open(io.BytesIO(z.read(name)), memmap=False)


def lc():
    from astropy.io import fits

    p = get(
        SPOC,
        "https://mast.stsci.edu/api/v0.1/Download/file/",
        dict(uri="mast:TESS/product/" + SPOC),
        b"SIMPLE",
    )
    return fits.open(p, memmap=False)


def digest(d, keys):
    h = hashlib.sha256()
    for k in keys:
        a = d[k].astype("<f8")
        a[np.isnan(a)] = np.nan
        h.update(str(a.shape).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def times(d):
    from astropy.coordinates import SkyCoord, get_body_barycentric

    # FFI TIMECORR belongs to a reference sky position. Correct at the target.
    # Ignoring the satellite offset from Earth can shift peaks by ~1.3 seconds.
    t = d["TIME"].astype(float) - d["TIMECORR"]
    ok = np.isfinite(t)
    a = Time(t[ok] + 56999.5, format="mjd", scale="tdb")
    b = (
        get_body_barycentric("earth", a).xyz.value.T
        @ SkyCoord(RA, DEC, unit="deg").cartesian.xyz.value
    )
    t[ok] += b * 499.004784 / 86400
    return t + 56999.5


def pixels(s):
    import warnings

    from astropy.wcs import WCS

    with cut(s) as hd:
        h = hd[1].header
        assert hd[0].header["SECTOR"] == s and h["TIMESYS"] == "TDB" and h["BJDREFI"] == 2457000
        d = hd[1].data
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            x, y = WCS(hd[2].header).all_world2pix([[RA, DEC]], 0)[0]
        assert max(abs(x - 5), abs(y - 5)) < 1.1
        t = times(d)
        im = d["FLUX"].astype(float)
        ok = (d["QUALITY"] == 0) & np.isfinite(t) & np.all(np.isfinite(im), axis=(1, 2))
        dt = h["TIMEDEL"] * 86400
        sha = digest(d, ["TIME", "TIMECORR", "FLUX", "QUALITY"])
        return t[ok], im[ok], x, y, dt, sha, len(t)


def short():
    with lc() as hd:
        h = hd[1].header
        d = hd[1].data
        assert (
            hd[0].header["TICID"] == 61510984
            and hd[0].header["SECTOR"] == 104
            and h["TIMESYS"] == "TDB"
            and h["BJDREFI"] == 2457000
        )
        ok = (d["QUALITY"] == 0) & np.isfinite(d["TIME"] + d["SAP_FLUX"])
        hashes = digest(d, ["TIME", "SAP_FLUX", "PDCSAP_FLUX", "QUALITY"])
        return (
            d["TIME"][ok] + 56999.5,
            d["SAP_FLUX"][ok].astype(float),
            d["PDCSAP_FLUX"][ok].astype(float),
            h["TIMEDEL"] * 86400,
            hashes,
            len(d),
        )


def ground():
    out = {}
    for tag, n, id in [
        ("curve", 6065, 158208631),
        ("neighbor", 6125, 158208632),
        ("sub", 5455, 158208631),
    ]:
        args = dict(band="all", cols="lean", rows="all", aperture="default", format="csv")
        if tag == "sub":
            args["product"] = "sub"
        url = f"https://asassn-v3.ifa.hawaii.edu/v3/stars/{id}/lc"
        p = get(tag + ".csv", url, args, b"# ")
        a = pd.read_csv(p, comment="#").rename(
            columns={"native_quality": "quality", "flux_mjy": "flux", "flux_err_mjy": "flux_err"}
        )
        if tag == "sub":
            assert a.source_id.eq(id).all() and a.image.is_unique
        else:
            assert (
                f'"star_id":{id}' in p.read_text(encoding="utf8")
                and not a.duplicated(["camera", "image_num"]).any()
            )
        assert len(a) >= n and a.bjd.is_unique
        a = a.sort_values("bjd")
        table = np.rec.fromarrays(
            [a.bjd - 2400000.5, a.flux, a.flux_err, a.quality, a.band, a.camera + "_" + a.field],
            names="t,f,e,q,band,cam",
            formats="f8,f8,f8,i4,U1,U22",
        )
        assert np.isfinite(table.f + table.e + table.t).all()
        out[tag] = table
        out[tag + "_hash"] = np.array([hashlib.sha256(p.read_bytes()).hexdigest()])
    np.savez_compressed("ground.npz", **out)


if __name__ == "__main__":
    import sys

    if (
        len(sys.argv) != 2
        or sys.argv[1] != "--archive-copy"
        or any(Path(x).exists() for x in ("gaia.npz", "ground.npz", "tess.npz"))
    ):
        raise SystemExit(
            "Run with --archive-copy in a new empty working directory. Existing data protected."
        )
    from sectors import sectors

    gaia(True)
    ground()
    sectors()
