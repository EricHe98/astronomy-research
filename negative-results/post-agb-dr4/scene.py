"""Astrometry and scene construction, including old high-proper-motion positions."""

import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from scipy.spatial.distance import cdist

from archive import C, names, sample


def arc(dec):
    return np.array([3600 * np.cos(np.radians(dec)), 3600.0])


def offset(t, pos):
    return (t[["ra", "dec"]].values - pos) * arc(pos[1])


def projected(t, pos, yr):
    return offset(t, pos) + t[["pmra", "pmdec"]].fillna(0).values * (
        (yr - t.ref_epoch.values[:, None]) / 1e3
    )


def sources(n, ver):
    t = pd.read_csv(
        C / f"dr{ver}_{names.index(n) // 5 * 5}.csv", dtype={"source_id": str}
    )
    r = sample.loc[n]
    loc = np.array([r.ra, r.dec])
    t["sep"] = np.linalg.norm(projected(t, loc, 2026), axis=1)
    return t[t.sep < 110].reset_index(drop=True)


def gaia(n):
    a = sources(n, 3)
    b = sources(n, 4)
    t = a[a.source_id == sample.loc[n, "dr3"]]
    assert len(t) == 1
    g = t.iloc[0]
    pos = np.array([g.ra, g.dec])
    for v in [a, b]:
        v["sep"] = np.linalg.norm(
            projected(v, pos, 2026) - projected(t, pos, 2026), axis=1
        )
    a = a.sort_values("sep").reset_index(drop=True)
    b = b.sort_values("sep").reset_index(drop=True)
    assert (
        b.iloc[0].sep < 0.25
        and abs(g.phot_g_mean_mag - b.iloc[0].phot_g_mean_mag) < 0.5
    )
    return a, b, pos


def scene(n, target_only=False):
    a, b, pos = gaia(n)
    assert b.iloc[0].source_id == str(sample.loc[n, "dr3"])
    if target_only:
        a, b = a.iloc[:1], b.iloc[:1]
    # Include DR3-only neighbours. Match releases at 2016 to avoid extrapolating
    # uncertain faint proper motions across a decade.
    lost = cdist(projected(a, pos, 2016), projected(b, pos, 2016)).min(axis=1) > 0.7
    g = pd.concat([b, a[lost]], ignore_index=True)
    at = projected(g, pos, 2026)
    d = np.linalg.norm(at - at[0], axis=1)
    # Keep every Gaia position in the central 20 arcsec. The 75 arcsec fit
    # includes fainter neighbours of reference stars and bright PSF wings.
    keep = (d < 21) | ((d < 84) & (g.phot_g_mean_mag.fillna(21) < 19.5))
    g = g[keep].reset_index(drop=True)
    xy = projected(g, pos, 2016)
    pm = g[["pmra", "pmdec"]].fillna(0).values / 1000
    plx = np.maximum(g.parallax.fillna(0).values, 0) / 1000
    ids = g.source_id.tolist()
    ir = np.zeros(len(g))
    for cat, date, radius in [
        ("irac", 2010.0, 2.1),
        ("mass", 2000.0, 2.1),
        ("wise", 2010.5, 3.2),
    ]:
        if target_only:
            break
        p = C / n / (cat + ".csv")
        t = pd.read_csv(p, dtype={"source_id": str})
        if not len(t):
            continue
        if cat == "irac":
            f = t[["i1_f_ap2", "i2_f_ap2"]].max(axis=1).fillna(0).values
        elif cat == "mass":
            f = 666.7e6 * 10 ** (-0.4 * t.k_m.fillna(23).values)
        else:
            f = 309.54e6 * 10 ** (-0.4 * t.w1mpro.fillna(23).values)
        for j in np.argsort(-f):
            where = offset(t.iloc[[j]], pos)[0]
            delta = np.linalg.norm(xy + pm * (date - 2016) - where, axis=1)
            # SEIP can contain the moving target at a different epoch.
            if cat == "irac":
                delta[0] = min(
                    np.linalg.norm(xy[0] + pm[0] * (u - 2016) - where)
                    for u in range(2003, 2021)
                )
            k = np.argmin(delta)
            if delta[k] < radius:
                if cat != "mass":
                    ir[k] = max(ir[k], f[j])
            elif np.linalg.norm(where - at[0]) < (78 if f[j] > 50 else 21) and f[j] > 8:
                xy = np.vstack((xy, where))
                pm = np.vstack((pm, [0.0, 0.0]))
                plx = np.r_[plx, 0]
                ir = np.r_[ir, f[j]]
                ids.append(f"{cat}-{j}")
    now = xy + pm * 10
    rad = np.linalg.norm(now - now[0], axis=1)
    sep = cdist(now, now) + np.eye(len(now)) * 1e3
    good = (rad > 18) & (rad < 63) & (sep.min(axis=1) > 10) & (ir > 180) & (ir < 6e4)
    ctrl = np.where(good)[0]
    ctrl = ctrl[np.argsort(-ir[ctrl])][:4]
    # All references are independent checks. No target-based WCS optimisation.
    grid = np.mgrid[-54:55:3, -54:55:3].reshape(2, -1).T
    grid = grid[np.linalg.norm(grid, axis=1) < 53] + now[0]
    dist = cdist(grid, now).min(axis=1)
    blank = []
    for _ in range(3):
        w = grid[dist.argmax()]
        blank.append(w)
        dist = np.minimum(dist, 0.8 * np.linalg.norm(grid - w, axis=1))
    ra, dec = np.radians(pos)
    proj = np.array(
        [
            [np.sin(ra), -np.cos(ra), 0],
            [np.cos(ra) * np.sin(dec), np.sin(ra) * np.sin(dec), -np.cos(dec)],
        ]
    )
    # Daily barycentric positions, interpolated on exact exposure times.
    mj = np.arange(60600.0, 62001.0, 2.0)
    earth = get_body_barycentric("earth", Time(mj, format="mjd", scale="utc")).xyz.value
    return {
        "pos": pos,
        "xy": xy,
        "pm": pm,
        "plx": plx,
        "mj": mj,
        "par": proj @ earth,
        "rad": rad,
        "ids": ids,
        "blank": np.array(blank),
        "ctrl": ctrl,
        "ir": ir,
    }


def places(s, mjd):
    fac = np.array([np.interp(mjd, s["mj"], u) for u in s["par"]])
    return s["xy"] + s["pm"] * ((mjd - 57388.5) / 365.25) + s["plx"][:, None] * fac
