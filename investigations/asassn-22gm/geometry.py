"""Resolve the dimensionless eclipse geometry, retaining inclination degeneracy."""

from functools import cache
import json

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.constants import GM_sun
from scipy.optimize import minimize
from scipy.special import roots_legendre
from timing import load_forecast, CACHE, VISITS, gaia, phase

EX, EW = roots_legendre(5)
MU, WT = roots_legendre(10)
MU, WT = (MU + 1) * 0.5, WT * 0.5
GM = GM_sun.to_value(u.km**3 / u.s**2)


@cache
def clock():
    """Load the archive clock only if requested. Plotting supplies its own."""
    return load_forecast()


def scale(m):
    return (GM * m * (clock()["period"] / (2 * np.pi)) ** 2) ** (1 / 3)


def area(d, a, b):
    """Intersection of circles, in the same length units squared."""
    r = np.minimum(np.maximum(d, abs(a - b)), a + b).clip(1.0e-14)
    x = (r * r + (a - b) * (a + b)) / (2 * r)
    y = r - x
    cap = a * a * np.arccos(np.clip(x / a, -1, 1)) + b * b * np.arccos(np.clip(y / b, -1, 1))
    cap -= r * np.sqrt(np.maximum(0.0, a * a - x * x))
    return np.where(d >= a + b, 0.0, np.where(d <= abs(a - b), np.pi * np.minimum(a, b) ** 2, cap))


def curve(t, r1, r2, cosi, fraction, limb, duration=4.42, *, period=None):
    """Circular projected separation, linear limb darkening, opaque round shadow."""
    if period is None:
        period = clock()["period"]
    sin2 = np.sin(2 * np.pi * (np.asarray(t)[:, None] + duration / 2 * EX) / period) ** 2
    d = np.sqrt(cosi**2 + (1 - cosi**2) * sin2) / r1
    k = r2 / r1
    overlap = (1 - limb) * area(d, 1.0, k)
    if limb:
        disk = area(d[:, :, None], np.sqrt(1 - MU**2), k)
        overlap += limb * (disk @ WT)
    return 1 - fraction * (overlap @ EW) / (2 * np.pi * (1 - limb / 3))


def dataset():
    ids, t, y, e, good = gaia()
    sel = ids.get_indexer(VISITS)
    xx = phase(t[sel], clock())
    m = good[sel]
    return xx[m], y[sel][m], e[sel][m], np.broadcast_to(np.arange(5)[:, None], m.shape)[m]


def fit(
    data, ratio=None, fixed=None, limb=0.35, floor=0.03, omit=-1, offset=False, freeclock=False
):
    # Fit ingress time, one common width and a constant uneclipsed component.
    # Alternative noise/shape choices and deletion of whole visits are explicit.
    xx, y, e, block = data
    keep = block != omit
    x, y, err, block = xx[keep], y[keep], np.hypot(e[keep], floor), block[keep]

    def unpack(p):
        r1 = p[0] * 0.01
        r2 = fixed if fixed else ratio * r1
        b = p[1] * r2
        return r1, r2, b, p[2]

    def cost(p):
        r1, r2, b, frac = unpack(p)
        dt = p[3]
        if offset:
            dt = dt + p[4:][block]
        if freeclock:
            dt = dt + p[4] * np.array([0.0, 1668.0, 37297.0, 51533.0, 50356.0])[block] / 51533.0
        a = curve(x - dt, r1, r2, b, frac, limb)
        # Four degrees of freedom give low influence to a single faulty CCD.
        lr = 2.5 * np.sum(np.log1p(((y - a) / err) ** 2 / 4))
        if offset:
            lr += 0.5 * np.sum((p[4:] / 2.0) ** 2)
        return lr

    # Use outer contact and central duration to initialize projected geometry.
    radius0 = 0.046
    if fixed:
        radius0 = min(radius0, 0.004 / fixed)
        b0 = np.sqrt(max(0.0, 1 - (0.086 / fixed) ** 2))
    else:
        radius0 = min(radius0, 0.063 / np.sqrt(ratio))
        b0 = np.sqrt(max(0.0, 1 - 1.85 / ratio))
    start = [100 * radius0, b0, 0.93, 0.0]
    bounds = [(0.35, 12.0), (0.0, 1.0), (0.5, 1.0), (-16.0, 16.0)]
    if offset:
        start += [0.0] * 5
        bounds += [(-10.0, 10.0)] * 5
    if freeclock:
        assert not offset
        start += [0.0]
        bounds += [(-20.0, 20.0)]
    result = minimize(
        cost, start, bounds=bounds, method="L-BFGS-B", options=dict(ftol=1.0e-10, maxiter=250)
    )
    r1, r2, b, frac = unpack(result.x)

    def interval(r):
        return clock()["period"] / np.pi * np.arcsin(np.sqrt(max(0.0, (r * r - b * b) / (1 - b * b))))

    outer = interval(r1 + r2)
    inner = interval(abs(r1 - r2))
    return dict(
        ratio=r2 / r1,
        r1=r1,
        r2=r2,
        b=b,
        inc=np.degrees(np.arccos(b)),
        frac=frac,
        shift=result.x[3],
        cost=result.fun,
        success=result.success,
        outer=outer,
        inner=inner,
        ingress=(outer - inner) / 2,
        limb=limb,
        floor=floor,
        omit=omit,
        offset=offset,
        clock_shift=p_adjust(result.x, freeclock),
    )


def p_adjust(p, freeclock):
    return p[4] / 51533.0 if freeclock else 0.0


def profile():
    d = dataset()
    rows = []
    for lim, floor, skip, off in [
        (0.35, 0.03, -1, False),
        (0, 0.03, -1, False),
        (0.7, 0.03, -1, False),
        (0.35, 0.06, -1, False),
        (0.35, 0.03, -1, True),
    ] + [(0.35, 0.03, j, False) for j in range(5)]:
        for k in [0.9, 1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 14.0, 18.0]:
            rows.append(fit(d, ratio=k, limb=lim, floor=floor, omit=skip, offset=off))
    f = pd.DataFrame(rows)
    f["dc"] = f.cost - f.groupby(["limb", "floor", "omit", "offset"]).cost.transform("min")
    f.to_csv(CACHE / "geometric.csv", index=False)
    print(
        f.head(15)[["ratio", "inc", "r1", "r2", "frac", "outer", "inner", "dc", "success"]]
        .round(4)
        .to_string(index=False)
    )
    print(
        f.pivot_table(
            index=["limb", "floor", "omit", "offset"], columns=f.ratio.round(2), values="dc"
        )
        .iloc[:, :6]
        .round(2)
    )
    print("convergence", sum(f.success), len(f))
    extra = []
    for skip in [-1, 0, 1, 2, 3, 4]:
        for k in [1.0, 1.5, 2.0, 3.0, 6.0, 12.0]:
            extra.append(fit(d, ratio=k, limb=0.7, floor=0.06, omit=skip, freeclock=True))
    z = pd.DataFrame(extra)
    z["dc"] = z.cost - z.groupby("omit").cost.transform("min")
    z.to_csv(CACHE / "skeptical.csv", index=False)
    print(z.pivot_table(index="omit", columns=z.ratio.round(2), values="dc").round(2))
    print("period ranges (s)", z.clock_shift.min(), z.clock_shift.max(), z.success.sum())
    return f


def variable_profile():
    """Can a change in the eclipse shape or a fluctuating baseline rescue equal radii?"""
    from scipy.optimize import least_squares

    x, y, e, visit = dataset()
    records = []
    for k in (1.0, 1.5, 2.0, 3.0, 6.0, 12.0):

        def residual(par):
            a, b, frac, dt = par[:4]
            times = dt + par[4:9][visit]
            f = curve(x - times, a, k * a, b * k * a, frac, 0.7)
            v = (y - (1 + par[9:][visit]) * f) / np.hypot(e, 0.06)
            robust = np.sign(v) * np.sqrt(5 * np.log1p(v * v / 4))
            return np.r_[robust, par[4:9] / 5, par[9:] / 0.04]

        opts = []
        for b in [0.001, 0.45, 0.85]:
            for start in [-15.0, 0.0, 15.0]:
                p = np.r_[0.085 / k / np.sqrt(1 - b * b), b, 0.93, start, np.zeros(10)]
                p[0] = min(0.119, p[0])
                lo = np.r_[0.0035, 0, 0.5, -50, np.full(5, -25), np.full(5, -0.2)]
                hi = np.r_[0.12, 1, 1, 50, np.full(5, 25), np.full(5, 0.2)]
                o = least_squares(residual, p, bounds=(lo, hi), x_scale="jac", max_nfev=450)
                if o.success:
                    opts.append(o)
        best = min(opts, key=lambda r: r.cost)
        records.append(
            dict(
                ratio=k,
                cost=best.cost,
                converged=len(opts),
                shift=best.x[3],
                largest_dt=np.max(np.abs(best.x[4:9])),
                largest_flux=np.max(np.abs(best.x[9:])),
            )
        )
    df = pd.DataFrame(records)
    df["dc"] = df.cost - df.cost.min()
    df.to_csv(CACHE / "variable.csv", index=False)
    print(df.round(3).to_string(index=False))


def auxiliary(grid):
    """Reserved, same-visit photometers. Flag semantics differ between AF and BP/RP."""
    import gzip

    import requests
    from timing import BASE, DAY, ID, Time

    p = CACHE / "epoch.csv.gz"
    if not p.is_file():
        args = dict(
            RETRIEVAL_TYPE="EPOCH_PHOTOMETRY",
            ID=ID,
            RELEASE="Gaia DR4",
            DATA_STRUCTURE="DATAMODEL_GAIA",
            FORMAT="csv",
            VALID_DATA="false",
        )
        r = requests.post("https://gea.esac.esa.int/data-server/data", data=args, timeout=(30, 300))
        r.raise_for_status()
        assert r.content.startswith(b"solution_id")
        p.write_bytes(gzip.compress(r.content))
    ccd = pd.read_csv(CACHE / "ccd.csv.gz", dtype=str).set_index("transit_id")
    transits = pd.read_csv(p, dtype=str).set_index("transit_id").loc[ccd.index]
    assert transits.source_id.eq(ID).all() and len(transits) == 70
    base = grid[(grid.limb == 0.35) & (grid.floor == 0.03) & (grid.omit == -1) & ~grid.offset]
    records = []
    for band, loc, duration in [("sm", 0, 2.85), ("bp", 10, 4.42), ("rp", 11, 4.42)]:
        raw = ccd if band == "sm" else transits
        flags = np.array([int(f[1:-1].split(",")[loc]) for f in raw.phot_ccd_proc_flags])
        # Bits 9:11 record corrections, 12 the presence of crowding metadata.
        # Keep a separate flag for the latter and report all five visits.
        bad = flags & (0xFFFF ^ (128 if band == "sm" else 0x1E80))
        t = raw[band + "_obs_time"].astype(float).to_numpy()
        f = raw[band + "_flux"].astype(float).to_numpy()
        e = raw[band + "_flux_error"].astype(float).to_numpy()
        good = (bad == 0) & np.isfinite(f + e + t) & (e > 0)
        ref = f[good & ~raw.index.isin(VISITS)]
        scale = np.median(ref)
        mad = 1.4826 * np.median(abs(ref / scale - 1))
        ii = raw.index.get_indexer(VISITS)
        dt = phase((Time(t[ii] + 2455197.5, format="jd", scale="tcb").tdb.jd - BASE) * DAY, clock())
        y = f[ii] / scale
        err = np.hypot(np.maximum(e[ii] / scale, mad), 0.03)
        for k in [1.0, 2.0, 3.0, 6.0, 18.0]:
            r = base.loc[np.isclose(base.ratio, k)].iloc[0]
            v = curve(dt - r["shift"], r.r1, r.r2, r.b, r.frac, r.limb, duration)
            for j, i in enumerate(ii):
                records.append(
                    dict(
                        band=band,
                        visit=j,
                        k=k,
                        n=len(ref),
                        baseline=scale,
                        scatter=mad,
                        flag=flags[i],
                        crowding=bool(flags[i] & 4096),
                        use=good[i],
                        dt=dt[j],
                        y=y[j],
                        err=err[j],
                        pred=v[j],
                        pull=(y[j] - v[j]) / err[j],
                    )
                )
    z = pd.DataFrame(records)
    z.to_csv(CACHE / "auxiliary.csv", index=False)
    print(z[z.k == 6].round(3).to_string(index=False))
    for band in ("sm", "bp", "rp"):
        b = z[(z.band == band) & z.use].copy()
        b["loss"] = 2.5 * np.log1p(b.pull**2 / 4)
        print(band, b.pivot_table(index="visit", columns="k", values="loss").round(3).to_string())
        print("sum", b.groupby("k").loss.sum().round(3).to_dict())


if __name__ == "__main__":
    auxiliary(profile())
    variable_profile()
