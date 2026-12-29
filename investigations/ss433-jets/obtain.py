"""Retrieve the public ESO Phase 3 spectra for SS 433. Raw files stay out of Git."""

from pathlib import Path
import hashlib, time
import numpy as np
from concurrent.futures import ThreadPoolExecutor

ROOT = Path(__file__).resolve().parent
C = ROOT.parents[1] / "data/cache/ss433"
SQL = """SELECT obs_id,obs_publisher_did,obs_collection,instrument_name,t_min,t_max,t_exptime,em_min,em_max,access_estsize,target_name,dataproduct_type,calib_level FROM ivoa.ObsCore WHERE s_ra BETWEEN 287.94 AND 287.97 AND s_dec BETWEEN 4.97 AND 5.00 AND instrument_name='XSHOOTER'"""


def roster():
    import pandas as pd, requests

    C.mkdir(exist_ok=True, parents=True)
    p = C / "inventory.csv"
    if not p.exists():
        r = requests.get(
            "https://archive.eso.org/tap_obs/sync",
            params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=SQL),
            timeout=120,
        )
        r.raise_for_status()
        assert b"obs_publisher_did" in r.content[:300]
        p.write_bytes(r.content)
    d = pd.read_csv(p)
    d = d.loc[
        (d.target_name == "SS 433")
        & (d.dataproduct_type == "spectrum")
        & (d.t_min < 58400)
    ].copy()
    d["arm"] = np.select([d.em_min < 4e-7, d.em_min < 9e-7], ["UVB", "VIS"], "NIR")
    d["mjd"] = np.floor(d.t_min).astype(int)
    d["product"] = d.obs_publisher_did.str.split("?", regex=False).str[-1]
    assert (
        d["product"].is_unique
        and len(d) == 66
        and (d.groupby(["arm", "mjd"]).size() == 1).all()
        and d.mjd.nunique() == 22
    )
    return d.sort_values(["mjd", "arm"]).reset_index(drop=True)


def fetch(i):
    import requests

    p = C / (i.replace(":", "-") + ".fits")
    if not p.exists():
        for attempt in range(5):
            try:
                r = requests.get(
                    "https://dataportal.eso.org/dataPortal/file/" + i, timeout=(30, 90)
                )
                r.raise_for_status()
                assert r.content.startswith(b"SIMPLE") and len(r.content) % 2880 == 0
                p.write_bytes(r.content)
                break
            except (requests.RequestException, AssertionError):
                if attempt == 4:
                    raise
                time.sleep(2 + attempt * 4)
    return p


def get(d):
    with ThreadPoolExecutor(3) as ex:
        return list(ex.map(fetch, d["product"]))


# Lower bound in nm and number of bins. Keep arm overlap for checks.
BANDS = {"UVB": (390, 554), "VIS": (539, 1005), "NIR": (1001, 2420)}
C_KMS = 299792.458
STEP = 80.0


def grid(arm):
    lo, hi = BANDS[arm]
    return np.exp(np.arange(0, np.log(hi / lo), STEP / C_KMS)) * lo


def bin_arm(arm, table):
    w, y, e, bad = [table[k] for k in ("WAVE", "FLUX", "ERR", "QUAL")]
    good = (bad == 0) & np.isfinite(y + e) & (e > 0)
    g = grid(arm)
    edge = g[0] * np.exp((np.arange(len(g) + 1) - 0.5) * STEP / C_KMS)
    a = np.searchsorted(w, edge)
    out = np.full((3, len(g)), np.nan, np.float32)
    for j, (l, r) in enumerate(zip(a[:-1], a[1:])):
        ok = good[l:r]
        n = ok.sum()
        out[2, j] = n
        if n < max(2, 0.6 * (r - l)):
            continue
        f = y[l:r][ok] * 1e15
        m = np.median(f)
        out[0, j] = m
        out[1, j] = (
            1.2533
            * max(1.4826 * np.median(abs(f - m)), np.median(e[l:r][ok]) * 1e15)
            / np.sqrt(n)
        )
    return out


def make(d):
    from astropy.io import fits
    from astropy.time import Time
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.utils import iers

    iers.conf.auto_download = False
    site = EarthLocation.from_geodetic(-70.4045, -24.6272, 2635)
    target = SkyCoord(287.956505, 4.982707, unit="deg")
    a = {}
    for row, p in zip(d.itertuples(), get(d), strict=True):
        with fits.open(p) as f:
            h = f[0].header
            assert h["OBJECT"] == "SS 433" and h["SPECSYS"] == "TOPOCENT"
            assert (
                abs(h["MJD-OBS"] - row.t_min) < 0.00001
                and abs(h["RA"] - 287.956505) < 0.004
                and abs(h["DEC"] - 4.982707) < 0.004
            )
            assert h["PROG_ID"] in ["099.D-0666(B)", "0101.D-0696(A)"]
            assert abs(h["WAVELMIN"] - 1e9 * row.em_min) < 0.1
            code = f"{row.mjd}_{row.arm}"
            t = (row.t_min + row.t_max) * 0.5
            v = target.radial_velocity_correction(
                obstime=Time(t, format="mjd", scale="utc"), location=site
            ).to_value("km/s")
            assert f[1].header["TUCD1"] == "em.wl;obs.atmos"
            table = f[1].data[0]
            science = hashlib.sha256()
            for key in ("WAVE", "FLUX", "ERR", "QUAL"):
                science.update(table[key].astype("<f8").tobytes())
            a[code] = bin_arm(row.arm, table)
            a[code + "_meta"] = np.array(
                [
                    row.product,
                    hashlib.sha256(p.read_bytes()).hexdigest(),
                    h["PROG_ID"],
                    h["PROCSOFT"],
                    str(t),
                    str(round(v, 3)),
                    str(row.t_exptime),
                    str(h["SPEC_RES"]),
                    science.hexdigest(),
                ]
            )
    return a


if __name__ == "__main__":
    new = make(roster())
    path = ROOT / "spectra.npz"
    if path.exists():
        # ESO rewrites timestamps on retrieval. Compare science columns instead.
        with np.load(path) as old:
            assert sorted(old) == sorted(new)
            for k, arr in new.items():
                if k.endswith("_meta"):
                    for j in [0, 2, 3, 6, 7, 8]:
                        assert arr[j] == old[k][j], (k, j)
                    assert np.allclose(
                        arr[4:6].astype(float),
                        old[k][4:6].astype(float),
                        rtol=0,
                        atol=[0.000001, 0.01],
                    )
                else:
                    np.testing.assert_allclose(arr, old[k], rtol=1e-5, atol=1e-7)
        print("All science digests and binned spectra match.")
    else:
        np.savez_compressed(path, **new)
