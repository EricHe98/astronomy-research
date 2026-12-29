"""Ground timings and the original eclipse clocks. Eclipses counted from Parsons."""

from pathlib import Path
import numpy as np
import pandas as pd
from sky import T0, P, K, PHI, YEARS, YR, regress, clean, project, LIGHT, CUT
from scipy.linalg import solve_triangular
from scipy.optimize import differential_evolution

ROOT = Path(__file__).resolve().parent


def ground(weak=False):
    a = pd.read_csv(ROOT / "literature.csv")
    t = a.bjd_minus_2450000
    raw = (t - T0 - P * a.cycle) * 86400
    assert (abs(raw) < 3600).all()
    a["oc"] = raw
    a["err"] = np.maximum(1.0, a.error_d * 86400)
    if not weak:
        a = a[a.error_d <= 0.0004]
    rows = []
    for (c, src), g in a.groupby(["cycle", "source"]):
        # Same eclipse, same time reference. Don't divide the error by sqrt(n).
        rows.append(
            [c, g.oc.mean(), max(g.err.min(), np.ptp(g.oc.to_numpy()) / 2), src]
        )
    b = pd.DataFrame(rows, columns="cycle oc err src".split())
    yr = np.floor((T0 + b.cycle * P - 1544.5) / YR).astype(int) + 2000
    b["group"] = b.src + yr.astype(str)
    return b


def han(n, mult=1.0):
    n = np.asarray(n)
    a = 2 * np.pi * P * n / (YR * YEARS) + np.radians(PHI)
    return (2.49e-5 + 7.88e-8 * n - mult * 6.1e-12 * n * n) * 86400 + K * np.sin(a)


def extreme(n, mult=1.0):
    # All signs perfectly aligned. Conservative linear propagation of the
    # printed marginals. Clock parameters shared by all subsequent eclipses.
    a = 2 * np.pi * P * n / (YR * YEARS)
    return (
        (3.35e-5 + 0.32e-5 + 1.5e-8 * np.abs(n) + mult * 0.65e-12 * n**2) * 86400
        + 5.01 * np.abs(np.sin(a + np.radians(PHI)))
        + K
        * np.abs(np.cos(a + np.radians(PHI)))
        * (np.radians(12.5) + np.abs(a) * 0.36 / YEARS)
    )


def pulley(n):
    return ((0.55410 - 0.554043) + (0.364139445 - P) * n - 1.74e-11 * n * n) * 86400


def orbit(t, p, e, f):
    # Time in years relative to CUT. Solve Kepler and retain both axes.
    m = 2 * np.pi * (np.asarray(t)[None, :] / p[:, None] + f[:, None])
    a = m.copy()
    for _ in range(11):
        a -= (a - e[:, None] * np.sin(a) - m) / (1 - e[:, None] * np.cos(a))
    return np.stack(
        [np.cos(a) - e[:, None], np.sqrt(1 - e[:, None] ** 2) * np.sin(a)], axis=2
    )


def times(n):
    return (T0 + P * n - CUT) / YR


def poly(n, order):
    return np.polynomial.polynomial.polyvander(times(n) / 10, order)


class Clock:
    def __init__(self, d, order=1, factor=1, shared=0.0):
        self.d = d
        self.n = d.cycle.to_numpy()
        self.t = times(self.n)
        self.order = order
        j = pd.get_dummies(d.group, dtype=float).to_numpy()
        jitter = np.where(d.src == "TESS", 0.0, 3.0)
        c = (
            np.diag(d.err**2) + (j * jitter[:, None]) @ (j * jitter[:, None]).T
        ) * factor**2
        if shared:
            program = pd.get_dummies(d.src, dtype=float).to_numpy()
            c += shared**2 * (program @ program.T)
        self.w = solve_triangular(np.linalg.cholesky(c), np.eye(len(d)), lower=True)
        self.a = self.w @ poly(self.n, order)
        self.v = self.w @ d.oc.to_numpy()
        self.q = clean(self.a)
        self.r = project(self.q, self.v)
        self.weight = (np.eye(len(d)) - self.q @ self.q.T) @ self.w
        self.cost = self.r @ self.r

    def simple(self, n, model=0):
        def design(x):
            z = poly(x, self.order)
            if model == 2:
                a = 2 * np.pi * P * x / (YR * YEARS)
                z = np.c_[z, np.cos(a), np.sin(a)]
            return z

        def add(x):
            return (
                K * np.sin(2 * np.pi * P * x / (YR * YEARS) + np.deg2rad(PHI))
                if model == 1
                else 0 * x
            )

        y = self.v - self.w @ add(self.n)
        a = self.w @ design(self.n)
        b, r = regress(a, y)
        g = design(n)
        v = g @ np.linalg.inv(a.T @ a) @ g.T
        return (
            g @ b + add(n),
            np.sqrt(np.diag(v)) * max(1, np.sqrt(r @ r / (len(y) - len(b)))),
            r @ r,
            b,
        )


class Joint:
    """Profile the two timing amplitudes exactly for each physical orientation."""

    def __init__(self, c, s=None):
        self.c = c
        self.s = s
        if s is not None:
            from sky import xy

            self.u = xy(s.d)
            self.epoch = (s.d.time.to_numpy() - CUT) / YR
            self.scale = s.plx / LIGHT / s.sig

    def parts(self, x):
        p, e, f, node, ci = x
        a = orbit(self.c.t, p, e, f)
        t = self.c.weight @ a
        rhs = t.transpose(0, 2, 1) @ self.c.r
        h = t.transpose(0, 2, 1) @ t
        if self.s is not None:
            s = self.s
            b = orbit(self.epoch, p, e, f)
            co = np.cos(node[:, None])
            si = np.sin(node[:, None])
            j, k = self.u.T
            al = (co * j + si * k)[:, :, None]
            ac = (-si * j + co * k)[:, :, None]
            # delay = K(sin(omega)*X+cos(omega)*Y) in seconds.
            # sky on nodes = K(cos(omega)*X-sin(omega)*Y)/sin(i)
            z = (
                (al * b[:, :, ::-1] * [-1.0, 1.0] + ac * b * ci[:, None, None])
                * self.scale[None, :, None]
                / np.sqrt(1.0 - ci**2)[:, None, None]
            )
            z = z - s.q @ (s.q.T @ z)
            h += z.transpose(0, 2, 1) @ z
            rhs += z.transpose(0, 2, 1) @ s.v
        else:
            z = None
        coeff = np.linalg.solve(h, rhs[:, :, None])
        return coeff, t, z

    def score(self, x, all_terms=False):
        a, t, z = self.parts(x)
        r = self.c.r - (t @ a)[:, :, 0]
        time = np.sum(r * r, axis=1)
        sky = np.zeros_like(time)
        if self.s is not None:
            w = (z @ a)[:, :, 0]
            sky = np.sum((self.s.v - w) ** 2, axis=1) - self.s.cost
        if all_terms:
            return time, sky, a[:, :, 0]
        return time + sky

    def search(self, period=(8, 40), emax=0.6, seed=348, pop=15):
        bounds = [
            period,
            (0.0, emax),
            (0.0, 1.0) if emax else (0.0, 0.0),
            (0.0, 2 * np.pi),
            (-0.999, 0.999),
        ]
        if self.s is None:
            bounds[3:] = [(0.0, 0.0), (0.0, 0.0)]

        def obj(x):
            return self.score(x) if x.ndim == 2 else self.score(x[:, None])[0]

        if any(a != b for a, b in bounds):
            res = differential_evolution(
                obj,
                bounds,
                vectorized=True,
                updating="deferred",
                popsize=pop,
                seed=seed,
                tol=1.0e-8,
                maxiter=520,
            )
            if not res.success:
                raise ArithmeticError(res.message)
            x = res.x
        else:
            x = np.array([a for a, b in bounds])
        t, s, a = self.score(x[:, None], True)
        return dict(
            period=x[0],
            e=x[1],
            phase=x[2],
            node=x[3],
            ci=x[4],
            ax=a[0, 0],
            ay=a[0, 1],
            k=np.linalg.norm(a[0]),
            time=t[0],
            sky=s[0],
            cost=t[0] + s[0],
        )

    def predict(self, r, n):
        p, e, f = [np.array([r[k]]) for k in ("period", "e", "phase")]

        def signal(m):
            return orbit(times(np.asarray(m)), p, e, f)[0] @ np.array(
                [r["ax"], r["ay"]]
            )

        c = self.c
        b = np.linalg.lstsq(c.a, c.v - c.w @ signal(c.n), rcond=None)[0]
        return signal(n) + poly(n, c.order) @ b


def search_pair(
    d, s, order, emax, period=(8, 40), factor=1.0, seeds=(348, 2096), pop=15, shared=0.0
):
    c = Clock(d, order, factor, shared)

    def fits(plate):
        j = Joint(c, plate)
        rows = [j.search(period, emax, seed, pop) for seed in seeds]
        a = min(rows, key=lambda r: r["cost"]).copy()
        a["spread"] = max(z["cost"] for z in rows) - a["cost"]
        return a

    a = fits(None)
    b = fits(s)
    return a, b


def sensitivity(all_data, s):
    from sky import Plate

    f = all_data
    d = f.loc[f.src != "TESS"]
    v = f.loc[f.src == "TESS"]
    for tag, g in [
        ("all", f),
        ("ground", d),
        ("weak", pd.concat([ground(True), v], ignore_index=True)),
        ("errors x2", f),
        ("AGIS", f),
        (
            "quadratic TESS",
            f.assign(oc=np.where(f.src == "TESS", f["curvature"], f.oc)),
        ),
    ] + [
        ("no " + k, f.loc[f.src != k])
        for k in ("WHT", "Han", "Pulley", "TUG", "A2-2", "A2-3")
    ]:
        a = s
        fac = 1.0
        if tag == "errors x2":
            a = Plate(s.d, floor=2 * max(0.1, s.scatter))
            fac = 2.0
        if tag == "AGIS":
            m = s.d.loc[s.d.agis >= 3].copy()
            m["al"] = m.agis_al
            a = Plate(m)
        for order, emax in [(2, 0), (2, 0.6), (1, 0.6)]:
            x, y = search_pair(g, a, order, emax, factor=fac)
            yield [
                tag,
                order,
                emax,
                x["cost"],
                y["cost"],
                y["cost"] - x["cost"],
                y["period"],
                y["e"],
                y["sky"],
                x["spread"],
                y["spread"],
            ]


def guards(j, r):
    # Independent reconstruction via rotations into north, east, line of sight.
    from sky import xy

    s = j.s
    n = j.c.n
    u = np.arctan2(r["ax"], r["ay"])
    p, e, f = r["period"], r["e"], r["phase"]
    node, ci = r["node"], r["ci"]
    inc = np.arccos(ci)
    rot = (
        np.array(
            [
                [np.cos(node), -np.sin(node), 0],
                [np.sin(node), np.cos(node), 0],
                [0, 0, 1.0],
            ]
        )
        @ np.array([[1, 0, 0], [0, ci, -np.sin(inc)], [0, np.sin(inc), ci]])
        @ np.array([[np.cos(u), -np.sin(u), 0], [np.sin(u), np.cos(u), 0], [0, 0, 1.0]])
    )

    def body(t):
        m = 2 * np.pi * ((t / p + f + 0.5) % 1 - 0.5)
        from scipy.optimize import brentq

        h = np.array([brentq(lambda a: a - e * np.sin(a) - b, -4, 4) for b in m])
        return (
            r["k"]
            / np.sin(inc)
            * np.c_[np.cos(h) - e, np.sqrt(1 - e * e) * np.sin(h), h * 0]
            @ rot.T
        )

    a = body((s.d.time.to_numpy() - CUT) / YR)
    al = s.plx * np.sum(xy(s.d) * a[:, :2], axis=1) / LIGHT
    b, z = regress(s.x / s.sig[:, None], (s.d.al.to_numpy() - al) / s.sig)
    assert abs(z @ z - s.cost - r["sky"]) < 1e-5
    c = j.c
    version = body(times(n))[:, 2]
    b, z = regress(c.a, c.v - c.w @ version)
    assert abs(z @ z - r["time"]) < 1e-5
    assert np.allclose(
        j.predict(r, n), poly(n, c.order) @ b + version, atol=1e-6, rtol=0
    )
    return b


def physical(j, r, m1=0.92):
    from scipy.optimize import brentq

    b = guards(j, r)
    a = r["k"] / LIGHT / np.sqrt(1 - r["ci"] ** 2)
    period = r["period"]
    mass = brentq(lambda m: m**3 / (m1 + m) ** 2 - a**3 / period**2, 0.0, 10.0)
    return dict(
        outer_mj=mass * 1047.35,
        relative_au=((m1 + mass) * period**2) ** (1 / 3),
        angular_mas=a * j.s.plx,
        periastron=2017.5 - period * r["phase"],
        inner_pdot=2 * b[2] * P / ((10 * YR) ** 2 * 86400) if len(b) == 3 else 0.0,
        inc=np.degrees(np.arccos(r["ci"])),
        rv_ms=2
        * np.pi
        * 299792458
        * r["k"]
        / (period * YR * 86400 * np.sqrt(1 - r["e"] ** 2)),
    )


def forecasts(d, f):
    c = Clock(d.loc[d.cycle <= 13999], 2)
    b = d.loc[d.cycle > 13999]
    v = f[f.dt == 120]
    n = v.cycle.to_numpy()
    for m in [0, 1, 2]:
        y, s, chi, p = c.simple(n, m)
        later = c.simple(b.cycle.to_numpy(), m)[0]
        yield dict(
            model=m,
            historical=chi,
            poly=p.tolist(),
            tess=y.tolist(),
            conditional_error=s.tolist(),
            rms_tess=float(np.mean((v.center - y) ** 2) ** 0.5),
            rms_curvature=float(np.mean((v.curvature - y) ** 2) ** 0.5),
            rms_later=float(np.mean((b.oc - later) ** 2) ** 0.5),
        )


def clock_envelope(d, f):
    # Unknown covariance. Sample the extreme combinations AND interior, as a
    # sensitivity exercise, giving every shape a new training-only polynomial.
    c = Clock(d.loc[d.cycle <= 13999], 2)
    v = f[f.dt == 120]
    grid = np.mgrid[-1:1:17j, -1:1:17j, -1:1:17j].reshape(3, -1)
    p, phi, k = (
        grid * np.array([0.36, 12.5, 5.01])[:, None]
        + np.array([YEARS, PHI, K])[:, None]
    )

    def delay(n):
        return k * np.sin(2 * np.pi * n[:, None] * P / YR / p + np.deg2rad(phi))

    co, z = regress(c.a, c.v[:, None] - c.w @ delay(c.n))
    n = v.cycle.to_numpy()
    y = poly(n, 2) @ co + delay(n)
    err = np.mean((y - v.center.to_numpy()[:, None]) ** 2, axis=0) ** 0.5
    return np.array([err.min(), np.median(err), err.max(), np.mean(err < 10)])


def bav():
    # S. Dufour timings in Paschke 2024. The Sun's barycentric
    # displacement is evaluated at HJD (geocentric iteration <0.1 ms).
    from astropy.time import Time
    from astropy.coordinates import SkyCoord, get_body_barycentric
    from astropy import units as u

    a = Time([2460124.51040, 2460331.70061, 2460360.46747], format="jd", scale="utc")
    pos = SkyCoord(201.7219636792, 45.546301596, unit="deg")
    shift = get_body_barycentric("sun", a.tdb).dot(pos.cartesian).to_value(u.au) * LIGHT
    dates = a.tdb.jd - 2450000 + shift / 86400
    n = np.rint((dates - T0) / P)
    return n, (dates - T0 - n * P) * 86400, shift


def predictions(d, s):
    # Source deletions are entire observing programs, not independent points.
    # These ranges describe model fragility, not a forecast confidence level.
    for tag in ("all", "WHT", "Han", "Pulley", "TUG", "TESS", "A2-2", "A2-3"):
        z = d.loc[d.src != tag]
        c = Clock(z, 2)
        j = Joint(c, s)
        for cap, last in [(0.6, 40), (0.8, 60)]:
            r = min(
                [j.search((8, last), cap, k) for k in (348, 2096)],
                key=lambda x: x["cost"],
            )
            n = np.array(
                [
                    int(round(((y - 2000) * YR + 1545 - T0) / P))
                    for y in [2025, 2026, 2027, 2028]
                ]
            )
            yield [tag, cap, r["period"], r["e"], r["cost"], r["sky"], *j.predict(r, n)]


def campaign_checks(d, f, g, s):
    # Retrospective. One bad year? Or a systematic clock offset per program?
    for h in sorted(set(d.loc[d.src == "Han", "group"])):
        a = list(forecasts(d.loc[d.group != h], f))
        x, y = search_pair(g.loc[g.group != h], s, 2, 0)
        yield [
            h,
            a[0]["rms_tess"],
            a[1]["rms_tess"],
            y["cost"] - x["cost"],
            y["spread"],
        ]
    for e in [0, 0.6]:
        x, y = search_pair(g, s, 2, e, shared=10)
        yield [f"10s/e{e}", x["cost"], y["cost"], y["cost"] - x["cost"], y["spread"]]
