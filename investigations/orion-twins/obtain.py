"""Public input retrieval. Nothing downloads on import or during replay."""

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import time, io
import requests
import numpy as np
import pandas as pd
from astropy.time import Time
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.utils import iers
import astropy.units as u
from astropy.constants import c

iers.conf.auto_download = False
C = Path(__file__).resolve().parents[2] / "data/cache/orion-bd"
objects = {
    "bd": (83.84104, -5.76905),
    "par": (83.79642, -5.61422),
    "jw": (83.80062, -5.52750),
}


def fetch(key, url, params, match, timeout=90):
    C.mkdir(exist_ok=True, parents=True)
    p = C / key
    if not p.exists():
        for i in range(5):
            try:
                r = requests.get(url, params=params, timeout=(12, timeout))
                r.raise_for_status()
                if match not in r.content:
                    raise ValueError((key, r.content[:300]))
                p.write_bytes(r.content)
                break
            except (requests.RequestException, ValueError):
                if i == 4:
                    raise
                time.sleep(2 + 4 * i)
    return p


def days(x, kind, name="bd"):
    # Full JD to BJD(TDB) - 2450000. HJD scale assumed UTC.
    n = SkyCoord(*objects[name], unit="deg").cartesian.xyz.value
    t = Time(np.asarray(x, float), format="jd", scale="utc").tdb
    vec = get_body_barycentric("sun" if kind == "hjd" else "earth", t).xyz
    return t.jd - 2450000 + (n @ vec / c).to_value(u.day)


def old(b):
    cat, col = (
        ("664/1154/table4", "HJD,DIcmag,e_DIcmag,Obs")
        if b == "I"
        else ("699/1196/table" + str(2 + "JHK".index(b)), "HJD,Dmag")
    )
    p = fetch(
        b + ".tsv",
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
        {"-source": "J/ApJ/" + cat, "-out.max": "unlimited", "-out": col},
        b"#Column",
    )
    data = [
        l.split("\t")
        for l in p.read_text(encoding="utf8").splitlines()
        if l.startswith("24") and "\t" in l
    ]
    d = pd.DataFrame(data, columns=col.split(",")).astype(float)
    assert len(d) > 50
    return pd.DataFrame(
        dict(
            t=days(d.HJD, "hjd"),
            raw=d.HJD,
            mag=d.iloc[:, 1],
            err=d.get("e_DIcmag", np.nan),
            obs=d.get("Obs", 0),
            band=b,
        )
    )


def legacy():
    with ThreadPoolExecutor(4) as pool:
        return pd.concat(list(pool.map(old, "IJHK")), ignore_index=True)


from astropy.table import Table


def ir(name, cat="neowiser_p1bs_psd"):
    ra, de = objects[name]
    p = fetch(
        name + "-" + cat + ".tbl",
        "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query",
        dict(
            catalog=cat,
            spatial="Cone",
            objstr=f"{ra} {de}",
            radius=2.5,
            radunits="arcsec",
            outfmt=1,
        ),
        b"mjd",
    )
    return Table.read(p, format="ascii.ipac").to_pandas()


def wise(name):
    blocks = []
    for cat in ["allwise_p3as_mep", "neowiser_p1bs_psd"]:
        d = ir(name, cat)
        aw = cat.startswith("all")
        for j in [1, 2]:

            def col(x):
                return d[f"w{j}{x}" + ("_ep" if aw else "")]

            x = d.mjd.to_numpy() + 2400000.5
            if not aw:
                x = x - (0.57 + (d.mjd < 57196.47882488).to_numpy()) / 86400
            blocks.append(
                pd.DataFrame(
                    dict(
                        t=days(x, "jd", name),
                        raw=d.mjd,
                        mag=col("mpro"),
                        err=col("sigmpro"),
                        chisq=col("rchi2"),
                        flag=d.cc_flags.str[j - 1].fillna("?"),
                        dist=d.dist,
                        nb=d.nb,
                        na=d.na,
                        q=d.qi_fact if aw else d.qual_frame,
                        band=f"W{j}",
                    )
                )
            )
    return pd.concat(blocks, ignore_index=True).sort_values("t")


import zipfile, gzip


def gaia():
    key = "gaia-epoch.csv"
    p = C / key
    if not p.exists():
        args = dict(
            RETRIEVAL_TYPE="EPOCH_PHOTOMETRY",
            ID="3017245105609559168",
            RELEASE="Gaia DR4",
            FORMAT="csv",
            DATA_STRUCTURE="DATAMODEL_GAIA",
            VALID_DATA="false",
        )
        r = requests.post(
            "https://gea.esac.esa.int/data-server/data", data=args, timeout=(25, 240)
        )
        r.raise_for_status()
        b = r.content
        if b.startswith(b"PK"):
            with zipfile.ZipFile(io.BytesIO(b)) as z:
                (part,) = [x for x in z.namelist() if x.endswith((".csv", ".csv.gz"))]
                b = z.read(part)
        if b.startswith(b"\x1f\x8b"):
            b = gzip.decompress(b)
        assert b"source_id" in b, b[:160]
        p.write_bytes(b)
    d = pd.read_csv(p, dtype={"source_id": str, "transit_id": str})
    assert set(d.source_id) == {"3017245105609559168"}
    return d


def ztf():
    p = fetch(
        "ztf_dr24.csv",
        "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",
        dict(ID="408204400007673", COLLECTION="ztf_dr24", FORMAT="csv"),
        b"mag",
    )
    return pd.read_csv(p)


from astropy.io import fits
from astropy.wcs import WCS
import warnings


def cube(name, s):
    ra, de = objects[name]
    p = fetch(
        f"{name}-{s}.zip",
        "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
        dict(ra=ra, dec=de, sector=s, x=15, y=15, units="px"),
        b"PK",
        400,
    )
    with zipfile.ZipFile(p) as z:
        (k,) = [v for v in z.namelist() if v.endswith(".fits")]
        with fits.open(io.BytesIO(z.read(k))) as h:
            assert h[0].header["SECTOR"] == s
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                wcs = WCS(h[2].header)
                xy = np.array(wcs.world_to_pixel_values(ra, de))
            t, f, q = [
                np.array(h[1].data[field]) for field in ("TIME", "FLUX", "QUALITY")
            ]
            assert f.shape[1:] == (15, 15) and np.max(np.abs(xy - 7)) < 1.5
            hdr = h[1].header
            assert (
                hdr["TIMESYS"] == "TDB"
                and hdr["BJDREFI"] == 2457000
                and hdr["TIMEPIXR"] == 0.5
            )
            return (
                t + 7000,
                f,
                q,
                xy,
                wcs,
                int(h[0].header["CCD"]),
                np.array([hdr["1CRV5P"], hdr["2CRV5P"]]),
            )


def prf(ccd, i, j):
    key = f"tess201910718190{ccd-1}-prf-1-{ccd}-row{i:04d}-col{j:04d}.fits"
    p = fetch(
        key,
        f"https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0004/cam1_ccd{ccd}/{key}",
        {},
        b"SIMPLE",
    )
    return fits.getdata(p)


def near(name):
    ra, de = objects[name]
    args = {
        "-source": "I/355/gaiadr3",
        "-c": f"{ra} {de}",
        "-c.rs": 115,
        "-out": "Source,RA_ICRS,DE_ICRS,Gmag,RPmag",
        "-out.max": "unlimited",
        "-sort": "Gmag",
    }
    p = fetch(
        f"{name}-field.tsv",
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
        args,
        b"#Column",
    )
    data = [
        l.split("\t")
        for l in p.read_text(encoding="utf8").splitlines()
        if l[:1].isdigit() and "\t" in l
    ]
    return pd.DataFrame(data, columns=["id", "ra", "dec", "G", "RP"]).apply(
        pd.to_numeric, errors="coerce"
    )
