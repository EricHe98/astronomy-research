"""Robustness checks. All masses here are conditional on the velocity curve."""

import numpy as np
from scipy.optimize import minimize_scalar
from joint import (
    DATA,
    NAMES,
    PERIODS,
    PRIMARY,
    RIVAL,
    IDS,
    RADII,
    Orbit,
    readings,
    velocity,
    axis,
    phot,
    interval,
    reduced,
    blocks,
)
from sky import AU, DAY, REF, plate
from light import angle, reserved, seasons
from ground import nights, lightfit


def sensitivity(i):
    o = Orbit(i)
    full = o.d
    modes = {}
    grid = np.arange(0.30, 1.551, 0.001)
    for label, kw in [
        ("joint", {}),
        ("dark", {"light": 0}),
        ("attenuation", {"scale": 0.82}),
        ("shape", {"shape": True}),
    ]:
        z = o.profile(grid, **kw)
        j = np.argmin(z["cost"])
        cost = z["cost"][j]
        delta = (o.profile([RIVAL[i]], **kw)["cost"][0] - cost) / 0.04
        modes[label] = np.r_[
            z["m"][j],
            z["tilt"][j],
            z["size"][j],
            cost / 0.04,
            delta,
            interval(z),
            interval(z, 0.2, 3.841),
        ]

    def estimate(inst):
        return inst.best(grid=grid)["m"]

    splits = {}
    for name, mask in [
        ("first", full.mjd < REF),
        ("last", full.mjd >= REF),
        ("fov0", full.fov == 0),
        ("fov1", full.fov == 1),
    ]:
        part = Orbit(i, d=full[mask], rv=o.rv)
        a = part.best(grid=grid)
        splits[name] = np.r_[
            a["m"], np.degrees(a["node"]), np.sign(a["cos"]), part.free[0]
        ]
    for name in ["uncorrected", "fov", "slope", "gate", "robust", "nop"]:
        splits[name] = [estimate(Orbit(i, kind=name, rv=o.rv))]
    for mode in ["all_al", "agis_al"]:
        d = readings(i, mode)
        if len(d) >= 15:
            splits[mode] = [estimate(Orbit(i, d=d, rv=o.rv))]
    if i in (0, 2):
        splits["rvs"] = [estimate(Orbit(i, rv=velocity(i, "RVS")[0][:2]))]
    b = blocks(full)
    deletions = [estimate(Orbit(i, d=full[b != k], rv=o.rv)) for k in np.unique(b)]
    # Conditional envelope over adopted stellar-mass brackets, plus the 0.20
    # mas working floor. Alternative calibration scales are reported separately.
    bracket = [(0.25, 0.35), (0.25, 0.30), (0.45, 0.53), (0.24, 0.32)][i]
    details = []
    for m1 in np.linspace(*bracket, 5):
        z = o.profile(grid, primary=m1)
        details.append(
            np.r_[m1, grid[z["cost"].argmin()], interval(z), interval(z, 0.2, 3.841)]
        )
    bounds = np.array(details)
    return (
        modes,
        splits,
        np.r_[
            min(deletions),
            max(deletions),
            np.std(deletions) * np.sqrt(len(deletions) - 1),
        ],
        np.r_[
            bounds[:, 2].min(),
            bounds[:, 3].max(),
            bounds[:, 4].min(),
            bounds[:, 5].max(),
        ],
    )


def slope_test():
    # A timing uncertainty in the early reference is common to all seasons.
    # Anchor the independently measured RV phase near the TRES observations.
    s = seasons()
    z = s[s.star == 3]
    angles = angle(*z.groupby(z.sector > 30)[["real", "imag"]].mean().values.T)
    a, b = nights()
    mean = lightfit(a, b)
    # Cross-products include both sites on the same date. Delete a calendar
    # night, not one instrument-night, in the pooled errors.
    days = np.unique(a[:, 2])
    c = np.array([b[a[:, 2] == d].sum(axis=0) for d in days])
    n = np.array([[0, 0, d, a[a[:, 2] == d, 3].sum()] for d in days])
    pooled = lightfit(n, c)
    other = lightfit(n, c, True)
    assert np.allclose(mean[2:6], pooled[2:6])
    p = reserved()
    times = np.array(
        [np.average(a[:, 2], weights=a[:, 3]), 58841.24, 59936.34, p["days"]]
    )
    obs = np.r_[pooled[-1], angles, p["angles"][1]]
    scale = 720e-6 / PERIODS[3] ** 2
    x = scale * (times - 58358)

    def line(ix, offset):
        X = x[ix, None]
        if offset:
            X = np.c_[X, np.ones(len(X))]
        y = obs[ix]
        beta = np.linalg.lstsq(X, y, rcond=None)[0]
        res = y - X @ beta
        return np.r_[beta, np.sum((res / 3) ** 2)]

    # Exact free ellipse vs linear period-error model at the TESS-implied P.
    dp = (obs[2] - obs[1]) / (x[2] - x[1])
    f = lambda u: np.sum(Orbit(3, period=PERIODS[3] + u * 1e-6).r ** 2)
    best = minimize_scalar(f, bounds=(-5, 5), method="bounded")
    return (
        times,
        obs,
        pooled,
        other,
        line(slice(1, None), True),
        line(slice(None), True),
        line(slice(None), False),
        np.r_[dp, best.x, (f(dp) - best.fun) / 0.04],
    )


def individual(i):
    o = Orbit(i)
    k, ph = o.rv
    a = o.free[0] / o.free[2]
    ratio = a / axis(o.p, PRIMARY[i], RIVAL[i])
    # Fraction of total G light from a *co-orbiting* secondary.
    required = (1 - ratio) * RIVAL[i] / (PRIMARY[i] + RIVAL[i])
    spot = RADII[i] * 695700 / AU * o.free[2]
    sat = o.best(grid=np.arange(0.30, 1.501, 0.001))
    sync = RADII[i] * 695700 * k / (AU * axis(o.p, PRIMARY[i], sat["m"]))
    return np.r_[required, phot(i, RIVAL[i]), spot, sync, sat["node"]]


def stability():
    for i in range(4):
        o = Orbit(i)
        print(
            NAMES[i],
            len(o.d),
            round(o.gain, 2),
            "sky",
            o.free.round(5),
            "extra",
            individual(i).round(4),
        )
        modes, splits, jack, bounds = sensitivity(i)
        for k, v in modes.items():
            print(k, v.round(4))
        print("checks", " ".join(f"{k}={v[0]:.3f}" for k, v in splits.items()))
        print("deletions", jack.round(3), "brackets", bounds)
    for v in slope_test():
        print(np.round(v, 5))


def profiles(i):
    """Probe nuisance assumptions in addition to the primary statistical scale."""
    o = Orbit(i)
    mgrid = np.arange(0.3, 1.551, 0.001)

    def solve(s, **kw):
        z = s.profile(mgrid, **kw)
        c = z["cost"]
        return np.r_[
            mgrid[np.argmin(c)], (c[np.argmin(abs(mgrid - RIVAL[i]))] - min(c)) / 0.04
        ]

    out = {}
    grid = np.array(DATA["models"][IDS[i]])
    out["hot"] = solve(o, light=np.interp(mgrid, grid[:, 1], grid[:, 4]))
    # Try a signed velocity scale shift, not just the formal SB1 uncertainties.
    v, err, d = velocity(i)
    for k in [-1, 1]:
        out["RV" + str(k)] = solve(
            Orbit(i, rv=o.rv + [k * max(0.5, err[0]), k * err[1]])
        )
    if i == 3:
        for day in d.day.unique():
            u = d[d.day != day]
            t = 2 * np.pi * u.phase
            a = np.c_[np.ones(len(u)), np.cos(t), np.sin(t)]
            b = np.linalg.lstsq(a, u.dv, rcond=None)[0]
            rv = np.r_[np.linalg.norm(b[1:]), np.arctan2(b[2], b[1]) / 2 / np.pi % 1]
            out[str(day)] = np.r_[solve(Orbit(i, rv=rv)), rv, np.linalg.cond(a)]
    return out


def repeat_null(i):
    # Retrospective fixed-period sign test. Use contiguous semesters and
    # explicitly remove both the plate and field template in each fit.
    o = Orbit(i)
    q = np.linalg.qr(np.c_[o.nuis, plate(o.d)[:, 4], o.full[:, 5:9]])[0]
    r = o.y - q[:, :-4] @ (q[:, :-4].T @ o.y)
    b = blocks(o.d)
    signs = 1.0 - 2.0 * ((np.arange(2 ** max(b))[:, None] >> np.arange(max(b) + 1)) & 1)
    gain = np.sum(((r * signs[:, b]) @ q[:, -4:]) ** 2, axis=1)
    return int(sum(gain[1:] >= gain[0] - 1e-9)), len(gain) - 1


def independent_min(i):
    """Cross-check the projected normal-equation solver in the original observations."""
    from scipy.optimize import least_squares

    o = Orbit(i)
    p = o.p
    w = 2 * np.pi * ((o.d.mjd.to_numpy() - REF) / p - o.rv[1])
    r = plate(o.d)

    def at(m, sign):
        a = axis(p, PRIMARY[i], m)
        sini = o.rv[0] * p * DAY / (2 * np.pi * a * AU)
        q = np.cos(w)
        u = sign * np.sqrt(1 - sini**2) * np.sin(w)
        f = a * (1 - phot(i, m) * (PRIMARY[i] + m) / m)

        def err(z):
            ang = z[0]
            dx = q * np.cos(ang) - u * np.sin(ang)
            dy = q * np.sin(ang) + u * np.cos(ang)
            model = r[:, 4] + f * (r[:, 0] * dx + r[:, 1] * dy)
            return reduced(np.c_[o.nuis, model], o.y)

        return min(
            np.sum(least_squares(err, [a], xtol=1e-11).fun ** 2)
            for a in (0.0, 2.0, 4.0)
        )

    for m in [o.best()["m"], RIVAL[i]]:
        alt = min(at(m, sign) for sign in [-1, 1])
        assert abs(o.profile([m])["cost"][0] + o.r @ o.r - alt) < 1e-7


def period_diagnostic():
    # Small period changes retime each TRES observation. Its original time
    # follows from the BJD day label, cycle phase and the reference period.
    v = velocity(3)[2]
    p = PERIODS[3]
    # Multiple cycles/day. Store the integer cycle in the velocity ledger.
    t = REF + (v.cycle + v.phase) * p
    assert np.all(np.floor(t) == v.day)

    def cost(change):
        a = 2 * np.pi * (t - 58358) / (p + change / 1e6)
        mat = np.c_[np.ones(len(a)), np.sin(a), np.cos(a)]
        err = v.err.to_numpy()
        return np.sum(reduced(mat / err[:, None], v.dv.to_numpy() / err) ** 2)

    best = minimize_scalar(cost, bounds=(-5, 5), method="bounded")
    return np.r_[best.x, best.fun, cost(0), cost(slope_test()[-1][0])]


def cross_forecast():
    """Retrospective observer diagnostic, never used to select either mass."""
    import datetime as dt

    v = velocity(3)[2]
    times, _, _, _, _, _, anchored, tmp = slope_test()
    p = PERIODS[3]
    obs = REF + (v.cycle + v.phase) * p
    dp = tmp[0] * 1e-6
    ep = np.hypot(3, 3) * p * p / (720 * (times[2] - times[1]))
    date = (dt.date(2027, 1, 15) - dt.date(1858, 11, 17)).days

    def fit(period):
        x = 2 * np.pi * (obs - 58358) / period
        b = np.linalg.lstsq(
            np.c_[np.ones(len(x)), np.cos(x), np.sin(x)], v.dv, rcond=None
        )[0]
        epoch = 58358 + period * (np.arctan2(b[2], b[1]) / (2 * np.pi) + 0.25)
        n = round((date + 1 / 3 - epoch) / period)
        return epoch + n * period

    comparison = fit(p)
    result = []
    for base, unc in [
        (p, 0.48e-6),
        (p + dp, ep),
        (p + anchored[0] * 1e-6, 3 * p * p / (720 * np.linalg.norm(times - 58358))),
    ]:
        crossing = fit(base)
        shift = 1440 * (crossing - comparison)
        # Conditional scales only. The sparse TRES phase is a separate systematic.
        scale = 720 * abs(fit(base + unc) - fit(base - unc))
        result.append(
            [
                base,
                crossing + 2400000.5,
                shift,
                scale,
                velocity(3)[0][0] * np.sin(2 * np.pi * (crossing - comparison) / base),
            ]
        )
    return np.array(result)


if __name__ == "__main__":
    stability()
