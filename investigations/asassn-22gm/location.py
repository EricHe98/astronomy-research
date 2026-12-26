"""Locate the eclipsed light using daily TESS difference images and Gaia neighbours."""

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.time import Time
from cutouts import cut
from optics import optics, response
from rivals import load_data
from scipy.optimize import least_squares
from timing import BASE, CACHE, DAY, DEC, ID, RA

NEIGHBOUR = "6670750927051623680"


def field():
    path = CACHE / "field.csv"
    if not path.exists():
        sql = (
            "select source_id,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,"
            "phot_rp_mean_mag,bp_rp,ruwe from gaiadr4.gaia_source where "
            "1=contains(point('ICRS',ra,dec),circle('ICRS',299.230125,-48.344549,0.07))"
        )
        r = requests.post(
            "https://gea.esac.esa.int/tap-server/tap/sync",
            data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=sql),
            timeout=180,
        )
        r.raise_for_status()
        assert r.content.startswith(b"source_id")
        path.write_bytes(r.content)
    a = pd.read_csv(path, dtype={"source_id": str})
    a["east"] = 3600 * (a.ra - RA) * np.cos(np.deg2rad(DEC))
    a["north"] = 3600 * (a.dec - DEC)
    a["d"] = np.hypot(a.east, a.north)
    return a.sort_values("d")


def offset(f, g, x, y, u, v, err, radius=0.74):
    def linear(loc):
        X, Y = loc
        psf = response(g, X, Y)[v, u]
        m = np.c_[psf, np.ones(len(u)), u - x, v - y]
        a = np.linalg.lstsq(m / err[:, None], f / err, rcond=None)[0]
        return (f - m @ a) / err

    best = least_squares(
        linear, [x, y], bounds=([x - radius, y - radius], [x + radius, y + radius])
    )
    return best.x - [x, y]


def calibrate(s, w, g, epoch):
    # Systematics from nearby isolated, bright reference stars. No
    # correction is inferred from the variability map of the target.
    with fits.open(cut(s)) as h:
        a = h[1].data
        static = np.nanmedian(a["FLUX"][a["QUALITY"] == 0][::12], axis=0)
    q = field().copy()
    q["x"], q["y"] = w.world_to_pixel_values(
        q.ra + q.pmra.fillna(0) * (epoch - 2017.5) / 3.6e6 / np.cos(np.deg2rad(q.dec)),
        q.dec + q.pmdec.fillna(0) * (epoch - 2017.5) / 3.6e6,
    )
    iy, ix = np.indices(static.shape)
    rows = []
    for r in q.itertuples():
        if not (r.phot_g_mean_mag < 15.5 and 0.6 < r.x < 13.4 and 0.6 < r.y < 13.4):
            continue
        dist = np.hypot(q.x - r.x, q.y - r.y)
        rivals = q[(dist < 2.2) & (dist > 0.01) & (q.phot_g_mean_mag < r.phot_g_mean_mag + 2.5)]
        if len(rivals):
            continue
        v, u = np.nonzero(np.hypot(ix - r.x, iy - r.y) < 2.5)
        z = offset(static[v, u], g, r.x, r.y, u, v, np.ones(len(u)))
        rows.append(dict(source_id=r.source_id, dx=z[0], dy=z[1]))
    ref = pd.DataFrame(rows)
    assert len(ref) >= 2
    ref.to_csv(CACHE / f"references{s}.csv", index=False)
    d = ref[["dx", "dy"]].to_numpy()
    return np.median(d, axis=0), np.std(d, axis=0, ddof=1), len(d)


def locate(s, a):
    x, y, w, g = optics(s)
    epoch = Time(BASE + np.mean(a["t"]) / DAY, format="jd", scale="tdb").jyear
    pos = field().iloc[0]
    assert pos.source_id == ID
    x, y = w.world_to_pixel_values(
        RA + pos.pmra * (epoch - 2017.5) / 3.6e6 / np.cos(np.deg2rad(DEC)),
        DEC + pos.pmdec * (epoch - 2017.5) / 3.6e6,
    )
    shift, scatter, n = calibrate(s, w, g, epoch)
    u, v = a["px"], a["py"]
    num = []
    den = []
    for day in np.unique(a["day"]):
        i = a["day"] == day
        c = a["X"][i] / a["e"][i] ** 2
        num.append(c @ a["img"][i])
        den.append(c @ a["X"][i])
    num = np.stack(num)
    den = np.array(den)
    image = num.sum(0) / den.sum()
    samples = (num.sum(0) - num) / (den.sum() - den[:, None])
    e = np.std(samples, 0) * np.sqrt(len(num) - 1)
    e = np.maximum(e, np.median(e) * 0.55)

    def position(f):
        d = offset(f, g, x + shift[0], y + shift[1], u, v, e)
        sat = w.pixel_to_world_values(x + d[0], y + d[1])
        return np.array([(sat[0] - RA) * np.cos(np.deg2rad(DEC)), sat[1] - DEC]) * 3600

    loc = position(image)
    jack = np.vstack([position(f) for f in samples])
    cov = np.cov(jack.T, bias=True) * (len(jack) - 1)
    # Charge the scatter of individual reference positions, not their mean.
    systematic = 21 * max(0.03, max(scatter))
    cov += np.eye(2) * systematic**2
    np.savez(
        CACHE / f"pos{s}.npz",
        image=image,
        noise=e,
        px=u,
        py=v,
        loc=loc,
        cov=cov,
        shift=shift,
        scatter=scatter,
        days=jack,
    )
    print(
        s,
        n,
        "dxy, rms",
        np.round(shift, 3),
        np.round(scatter, 3),
        "East, North (arcsec)",
        loc.round(2),
        np.sqrt(np.diag(cov)).round(2),
    )
    return loc, cov


if __name__ == "__main__":
    out = [locate(s, a) for s, a in load_data().items()]
    inv = np.stack([np.linalg.inv(cov) for _, cov in out])
    locs = np.stack([r for r, _ in out])
    cov = np.linalg.inv(inv.sum(0))
    center = cov @ np.einsum("iab,ib->a", inv, locs)
    print(
        "center and errors",
        center,
        np.sqrt(np.diag(cov)),
        "across sectors",
        np.std(locs, 0, ddof=1) / 2,
    )
    print(field().head(3)[["source_id", "east", "north", "phot_g_mean_mag", "bp_rp"]])
