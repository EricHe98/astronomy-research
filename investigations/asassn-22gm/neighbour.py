"""Test the brighter neighbor on Gaia exposures and report ground coverage."""

import gzip
import json

import numpy as np
import pandas as pd
import requests
from astropy.time import Time
from location import NEIGHBOUR
from timing import BASE, CACHE, DAY, DEC, ID, RA, VISITS, gaia, phase, prediction


def neighbor():
    p = CACHE / "companion.csv.gz"
    if not p.exists():
        args = dict(
            RETRIEVAL_TYPE="EPOCH_PHOTOMETRY_CCD",
            ID=NEIGHBOUR,
            RELEASE="Gaia DR4",
            DATA_STRUCTURE="DATAMODEL_GAIA",
            FORMAT="csv",
            VALID_DATA="false",
        )
        r = requests.post("https://gea.esac.esa.int/data-server/data", data=args, timeout=(30, 300))
        r.raise_for_status()
        assert r.content.startswith(b"solution_id")
        p.write_bytes(gzip.compress(r.content))
    q = pd.read_csv(p, dtype=str)
    assert (q.source_id == NEIGHBOUR).all()

    def arr(k):
        return np.array([np.fromstring(s[1:-1].replace("null", "nan"), sep=",") for s in q[k]])

    t = arr("af_obs_time")
    ct = np.full_like(t, np.nan)
    ok = np.isfinite(t) & (t > 1500) & (t < 4000)
    ct[ok] = (Time(2455197.5, t[ok], format="jd", scale="tcb").tdb.jd - BASE) * DAY
    mask = ok & np.isin(arr("phot_ccd_proc_flags")[:, 1:10], [0, 128])
    f = np.where(mask, arr("af_flux"), np.nan)
    f /= np.nanmedian(f, 0)
    ids, b, y, e, use = gaia()
    events = []
    for j in ids.get_indexer(VISITS):
        d = np.nanmedian(ct - b[j], 1)
        k = np.nanargmin(abs(d))
        assert abs(d[k]) < 1
        events.append((ct[k], f[k]))
        print(ids[j], round(d[k], 3), f[k].round(3), np.round(y[j], 2))
    return np.array(events)


def skymapper():
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.utils import iers

    iers.conf.auto_download = False
    q = "select p.object_id,p.image_id,p.filter,p.mag_psf,p.e_mag_psf,p.flags,p.imaflags,i.date,i.exp_time from dr4.photometry as p join dr4.images as i on p.image_id=i.image_id where p.object_id in (480799949,480799950)"
    url = "https://api.skymapper.nci.org.au/public/tap/sync"
    p = CACHE / "sky_pair.csv"
    if not p.exists():
        r = requests.get(
            url, params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=140
        )
        r.raise_for_status()
        if r.content.strip().startswith(b"<"):
            raise ValueError(r.text[:550])
        p.write_bytes(r.content)
    x = pd.read_csv(p)
    print(len(x), x.columns.tolist())
    loc = EarthLocation.from_geodetic(149.066, -31.274, 1165)
    t = Time(
        x.date.to_numpy() + x.exp_time.to_numpy() / 172800, format="mjd", scale="utc", location=loc
    )
    x["t"] = ((t.tdb + t.light_travel_time(SkyCoord(RA, DEC, unit="deg"))).jd - BASE) * DAY
    m = json.loads((CACHE / "forecast.json").read_text())
    x["off"] = phase(x.t, m)
    x["pred"] = prediction(x.t, x.exp_time, m)
    print(x.groupby("object_id").pred.agg(["size", "max", "sum"]))
    print(x.sort_values("pred", ascending=False).head(6).round(3).to_string(index=False))


def getim(gid):
    p = CACHE / "windows.csv.gz"
    if not p.exists():
        data = dict(
            RETRIEVAL_TYPE="EPOCH_IMAGE",
            ID=str(gid),
            RELEASE="Gaia DR4",
            DATA_STRUCTURE="DATAMODEL_GAIA",
            FORMAT="csv",
            VALID_DATA="false",
        )
        r = requests.post("https://gea.esac.esa.int/data-server/data", data=data, timeout=(25, 240))
        r.raise_for_status()
        assert r.content.startswith(b"solution_id"), r.text[:240]
        p.parent.mkdir(exist_ok=True)
        p.write_bytes(gzip.compress(r.content))
    return (
        pd.read_csv(p, dtype={"transit_id": str}).sort_values("transit_id").reset_index(drop=True)
    )


def seq(s):
    return np.fromstring(str(s)[1:-1].replace("null", "nan"), sep=",")


def nuclear(v):
    out = np.full((len(v), 8, 6), np.nan)
    for i, r in v.iterrows():
        if r.g_class not in [2, 3]:
            continue
        width = 12 if r.g_class == 3 else 18
        d = seq(r.af19_samples)[width - 6 :].reshape(-1, width)
        d = d[:, width // 2 - 6 : width // 2 + 6]
        bg = np.c_[np.mean(d[:, :2], axis=1), np.mean(d[:, -2:], axis=1)]
        minbg = bg.min(1)
        # Max central 5 samples, avoiding 2 outermost samples on each side.
        core = np.max([d[:, j : j + 5].sum(1) for j in [2, 3, 4, 5]], axis=0)
        spread = abs(bg[:, 0] - bg[:, 1])
        spread = np.divide(
            spread, core - 5 * minbg, out=np.full(len(d), np.nan), where=core - 5 * minbg > 0
        )
        out[i, : len(d), :] = np.c_[
            core - 5 * minbg,
            spread,
            minbg,
            core,
            12 * 4.42 * seq(r.background)[2 : len(d) + 2],
            d[:, 3:9].max(1) - minbg,
        ]
    return out


def images():
    ids, t, f, e, use = gaia()
    im = getim(ID).set_index("transit_id")
    assert im.index.is_unique
    core = nuclear(im.reindex(ids).reset_index())[:, :, 0]
    mask = use[:, 1:]
    core /= np.nanmedian(np.where(mask, core, np.nan), axis=0)
    for j in ids.get_indexer(VISITS):
        y = np.where(mask[j], f[j, 1:], np.nan)
        z = np.where(mask[j], core[j], np.nan)
        first = np.nanargmin((y[:-1] + y[1:]) / 2)
        pair = np.arange(first, first + 2)
        other = np.setdiff1d(np.arange(8), pair)

        def drop(u):
            return 1 - np.nanmean(u[pair]) / np.nanmedian(u[other])

        print(ids[j], "catalogue and image-core contrasts", np.round([drop(y), drop(z)], 3))


if __name__ == "__main__":
    neighbor()
    images()
    skymapper()
