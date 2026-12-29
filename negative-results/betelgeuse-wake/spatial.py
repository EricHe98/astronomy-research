"""Spatial check in separate STIS orders. Signs follow the sky, not scan order."""

import sys

import numpy as np
from astropy.io import fits

from obtain import load
from profiles import LIGHT, TERMS
from ratio import FE, compute, data
from test import assemble

VISITS = ["odxg07", "odxg08", "ofgk01", "ofgk02", "ofgk03"]
c_air = np.array([2325.398, 2328.122])
u = (1e4 / c_air) ** 2
rest = np.r_[
    2796.352,
    2803.531,
    c_air * (1 + 1e-8 * (8342.13 + 2406030 / (130 - u) + 15997 / (38.9 - u))),
]


def extract(d):
    pairs = []
    for row in d.itertuples():
        with fits.open(load(row.id)) as h:
            t = h[1].data
            hd = h[1].header
            east = (
                3.6e6
                * (hd["RA_APER"] - h[0].header["RA_TARG"])
                * np.cos(np.deg2rad(hd["DEC_APER"]))
            )
            north = 3.6e6 * (hd["DEC_APER"] - h[0].header["DEC_TARG"])
            w = t["WAVELENGTH"]
            # Relative near-UV spatial light profile, independent of science lines.
            mask = (w > 2900) & (w < 3000) & ((t["DQ"] & hd["SDQFLAGS"]) == 0)
            sky = np.nanmedian(t["FLUX"][mask]) * 1e12
            order = np.abs(w.mean(axis=1)[:, None] - rest).argmin(axis=0)
            parts = np.full((4, 4, 84), np.nan, dtype="<f4")
            for j, k in enumerate(order):
                q = t[k]
                v = (q["WAVELENGTH"] / rest[j] - 1) * LIGHT - 20.7
                i = abs(v) < 185
                assert i.sum() > 55
                parts[j, :, : i.sum()] = np.array(
                    [
                        v[i],
                        1e12 * q["FLUX"][i],
                        1e12 * q["ERROR"][i],
                        q["DQ"][i] & hd["SDQFLAGS"],
                    ]
                )
            pairs.append((parts, east, north, sky))
    spec, x, y, f = map(np.stack, zip(*pairs))
    np.savez_compressed(
        "spatial.npz", ids=d.id.to_numpy("U9"), spec=spec, x=x, y=y, uv=f
    )


def carbon(s, dv, lim=40, sky=True):
    v, y, e, m = s[:, 2:].transpose(2, 0, 1, 3)
    x = abs(v - dv)
    ok = (m == 0) & (e > 0) & np.isfinite(y)
    bg = np.nanmedian(np.where(ok & (x >= 55) & (x <= 80), y, np.nan), axis=2)
    w = np.clip(
        0.5 + (lim - x) / np.nanmedian(np.diff(v, axis=2), axis=2)[:, :, None], 0, 1
    )
    z = np.where(ok, w, 0)
    n = z.sum(axis=2)
    f = (z * np.where(ok, y, 0)).sum(axis=2) / np.maximum(n, 1) - (bg if sky else 0.0)
    good = (n > 0) & (f > 0) & (n >= 0.85 * np.nansum(w, axis=2))
    return np.diff(-np.log(np.where(good, f, np.nan)), axis=1).ravel()


def setup(d, s, redraw=False):
    pick = d["sample"].isin(["hst", "older"])
    a = assemble(d, s)[pick].reset_index(drop=True)
    if redraw:
        extract(a)
    with np.load("spatial.npz") as z:
        assert np.array_equal(a.id, z["ids"])
        a["east"], a["north"], a["uv"] = z["x"], z["y"], z["uv"]
        sp = z["spec"].astype(float)
    a["visit"] = a.id.str[:6]
    a["mas"] = np.rint(1000 * a.offset).astype(int)
    fixed = a.dv.to_numpy()[:, None, None]
    mg, pk, _sn, _cov, b, r = compute(
        sp[:, :2], fixed, lower=np.full(2, 45), upper=np.full(2, 155)
    )
    for j, name in enumerate(["k", "h"]):
        a[name] = np.where(np.isfinite(mg[:, j]), pk[:, j], np.nan)
        a[name + "int"] = mg[:, j]
        a[name + "flux"] = b[:, j] + r[:, j]
    a["carbon"] = carbon(sp, fixed)
    a["unsub"] = carbon(sp, fixed, sky=False)
    a["c30"] = carbon(sp, fixed, lim=30)
    a["c50"] = carbon(sp, fixed, lim=50)
    fe = s[pick]
    f, peaks, _, _, b, r = compute(fe, fixed)
    a["iron"] = np.mean(f[:, FE], axis=1)
    a["peakFe"] = np.mean(peaks[:, FE], axis=1)
    a["rawFe"] = np.mean(compute(fe)[0][:, FE], axis=1)
    a["ironflux"] = np.mean((b + r)[:, FE], axis=1)
    ok = (
        (a.phase >= 0.40)
        & (a.phase < 0.47)
        & (abs(a.pa + 135) <= 10)
        & (a["sample"] == "hst")
    )
    assert set(a.visit[ok]) == set(VISITS)
    assert np.all(
        np.sign(a.north[ok & (a.mas != 0)]) == np.sign(a.mas[ok & (a.mas != 0)])
    )
    return a, sp, fe


def contrasts(a, rad=50, cols=None):
    cols = cols or [
        "iron",
        "peakFe",
        "rawFe",
        "k",
        "kint",
        "h",
        "hint",
        "carbon",
        "unsub",
        "c30",
        "c50",
    ]
    g = a.groupby(["visit", "mas"])[cols].mean()
    return g.xs(rad, level=1) - g.xs(-rad, level=1)


def show(a):
    print(
        "Native positive minus negative offsets, NW minus SE on the 5 comparison visits."
    )
    for r in (25, 50, 75):
        print(r, contrasts(a, r).loc[VISITS].round(3).to_string())
    print(contrasts(a, 50, TERMS + ["dv"]).loc[VISITS].round(3))
    print(
        a[a.visit.isin(VISITS) & (abs(a.mas) <= 50)][
            ["id", "mas", "uv", "iron", "ironflux", "k", "kflux", "carbon"]
        ]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    show(setup(*data(), redraw="--extract" in sys.argv)[0])
