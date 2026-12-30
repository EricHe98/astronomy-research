"""Test the independent light curves against the locked velocity clocks."""

import numpy as np
import pandas as pd
from calibrate import ROOT, xy, REF
from split import FROZEN

FILES = {
    19: "tess2019331140908-s0019-0000000429102184-0164-s",
    43: "tess2021258175143-s0043-0000000429102184-0214-s",
    44: "tess2021284114741-s0044-0000000429102184-0215-s",
    59: "tess2022330142927-s0059-0000000429102184-0248-s",
    86: "tess2024326142117-s0086-0000000429102184-0283-s",
}


def extract(item):
    from astropy.io import fits
    from obtain import download, C

    sector, stem = item
    file = stem + "_lc.fits"
    p = download(
        C / file,
        f"https://stpubdata.s3.amazonaws.com/tess/public/tid/s{sector:04d}/0000/0004/2910/2184/{file}",
        {},
        b"SIMPLE",
    )
    with fits.open(p) as h:
        assert h[0].header["TICID"] == 429102184 and h[0].header["SECTOR"] == sector
        a = h[1].data
        assert h[1].header["TIMESYS"] == "TDB"
        ok = (a["QUALITY"] == 0) & np.isfinite(
            a["TIME"] + a["SAP_FLUX"] + a["PDCSAP_FLUX"]
        )
        t = a["TIME"][ok] + 56999.5
        # Spacecraft orbits, split about the central downlink.
        k = np.where((t[:-1] > t.min() + 9) & (t[:-1] < t.max() - 9))[0]
        br = k[np.argmax(np.diff(t)[k])] + 1
        q = pd.DataFrame(
            dict(
                time=t,
                sector=sector,
                part=(np.arange(len(t)) >= br).astype(int),
                sap=a["SAP_FLUX"][ok].astype(float),
                pdc=a["PDCSAP_FLUX"][ok].astype(float),
                sky=a["SAP_BKG"][ok].astype(float),
            )
        )
        q["bin"] = np.floor((t - t.min()) * 48).astype(int)
        b = q.groupby(["sector", "part", "bin"]).median()
        b["n"] = q.groupby(["sector", "part", "bin"]).size()
        print(
            sector,
            len(a),
            len(t),
            len(b),
            t[br - 1 : br + 1],
            h[1].header["CROWDSAP"],
            flush=True,
        )
        return b.reset_index()


def download():
    from concurrent.futures import ThreadPoolExecutor
    from obtain import write

    with ThreadPoolExecutor(3) as pool:
        write(
            pd.concat(list(pool.map(extract, FILES.items())), ignore_index=True),
            "light",
        )


def tide(t, p, mass=2.4):
    P, e, T, w, K = p
    a = xy(t, P, e, -2 * np.pi * T)
    nu = np.arctan2(a[:, 1], a[:, 0])
    sini = (1.036149e-7 * K**3 * P * (1 - e**2) ** 1.5 / mass) ** (1 / 3)
    return (1 - 3 * sini**2 * np.sin(nu + w) ** 2) / np.linalg.norm(a, axis=1) ** 3


def blocks(q, flux="sap", order=2):
    out = []
    for (sector, part), u in q.groupby(["sector", "part"]):
        t = u.time.to_numpy()
        B = np.polynomial.legendre.legvander((t - t.mean()) / 7, order)
        y = u[flux].values
        out.append((int(sector), t, 1e6 * (y / np.median(y) - 1), B))
    return out


def score(q, p, flux="sap", order=2, shift=0):
    rows = []
    for sector, t, y, B in blocks(q, flux, order):
        data = np.c_[y, tide(t - p[0] * shift, p)]
        yy, x = (data - B @ np.linalg.lstsq(B, data, rcond=None)[0]).T
        rows.append([sector, x @ yy, x @ x, yy @ yy, len(t)])
    a, b, c, n = np.sum(rows, axis=0)[1:]
    return np.array(
        [a / b, a / np.sqrt(b * c), np.sqrt(c / n), np.sqrt((c - a * a / b) / n)]
    )


def photometric(p, R=1.4, m=2.4, alpha=1.3, dilution=0.944):
    a = (m * (p[0] / 365.25) ** 2) ** (1 / 3) * 215.032
    sini = (1.036149e-7 * p[4] ** 3 * p[0] * (1 - p[1] ** 2) ** 1.5 / m) ** (1 / 3)
    scale = 1e6 * 2 * alpha / 3 * (R / a) ** 3 * dilution
    g = tide(np.linspace(57754.0, 57754.0 + p[0], 2000), p, m)
    return np.array(
        [a, a * (1 - p[1]), np.degrees(np.arcsin(sini)), scale, scale * np.ptp(g)]
    )


def sweep(q, p, flux="sap"):
    out = []
    for _, t, y, B in blocks(q, flux):
        t0 = t[:, None] - np.arange(100) * p[0] / 100.0
        x = tide(t0.flatten(), p).reshape(t0.shape)
        data = np.c_[y, x]
        y, *cols = (data - B @ np.linalg.lstsq(B, data, rcond=None)[0]).T
        z = np.array(cols)
        out.append(np.stack([z @ y, np.sum(z * z, axis=1)]))
    a, b = np.sum(out, axis=0)
    diff = np.array(out)
    drops = (a[0] - diff[:, 0, 0]) / (b[0] - diff[:, 1, 0])
    return np.array(
        [
            a[0] / b[0],
            np.min(drops),
            np.max(drops),
            np.max(abs(a / b)),
            np.count_nonzero(abs(a / b) >= abs(a[0] / b[0])),
        ]
    )


def scan(q, flux):
    from astropy.timeseries import LombScargle

    b = blocks(q, flux)
    y = np.concatenate(
        [y - B @ np.linalg.lstsq(B, y, rcond=None)[0] for k, t, y, B in b]
    )
    t = np.concatenate([t for k, t, y, B in b])
    f = np.arange(0.02, 8, 0.00005)
    a = LombScargle(t, y).power(f, method="fast")
    return 1 / f[np.argmax(a)], a.max()
