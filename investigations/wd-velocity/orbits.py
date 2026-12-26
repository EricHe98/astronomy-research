"""Independent circular-orbit predictions. Common barycentric times; instrument offsets float."""

import numpy as np
import pandas as pd
from archive import P, tag
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers
from desi import desi
from follow import NAMES, Z
from scipy.optimize import minimize_scalar
from scipy.special import logsumexp

iers.conf.auto_download = False
APO = EarthLocation.from_geodetic(-105.8203, 32.7803, 2788)
KITT = EarthLocation.from_geodetic(-111.59989, 31.9633, 2120)
PAL = EarthLocation.from_geodetic(-116.863, 33.357, 1706)


def bjd(mjd, site, pos, scale):
    t = Time(np.asarray(mjd), format="mjd", scale=scale, location=site)
    return (t.tdb + t.light_travel_time(pos)).mjd


def observations(key, kind="published", floor=15, extra=True):
    sample = pd.read_parquet(P / "sample.parquet")
    star = sample[sample.source_id == key].iloc[0]
    pos = SkyCoord(star.ra, star.dec, unit="deg")
    a = pd.read_csv(P / "hunt_measured.csv")
    a = a[(a.tag == tag(key)) & a.good].copy()
    if NAMES[key] == "J0657" and extra:
        a = pd.concat([a, pd.read_csv(Z / "extra.csv").query("good")])
    out = pd.DataFrame(
        dict(
            t=bjd(a.t.to_numpy() / 86400, APO, pos, "tai"),
            s=a.s.to_numpy(),
            v=a.v.to_numpy(),
            e=np.hypot(a.err.to_numpy(), floor),
            site="APO",
            exp=a.exp.to_numpy(),
        )
    )
    if kind in ("no_alpha", "alpha"):
        assert np.array_equal(a.exp, out.exp)
        if kind == "no_alpha":
            out.v = a.omit0.to_numpy()
            out.e = np.hypot(
                1 / np.sqrt((a[["e1", "e2", "e3"]].to_numpy() ** -2).sum(axis=1)), floor
            )
            kind = "blue"
        else:
            out.v = a.v0.to_numpy()
            out.e = np.hypot(a.e0.to_numpy(), floor)
            kind = "red"
    if NAMES[key] == "J0831" and extra:
        x = desi()
        t = bjd(x.MJD + x.EXPTIME / 172800, KITT, pos, "utc")
        # DESI table gives a geometrically corrected mid-UTC, not a TDB MJD.
        assert np.all(np.abs((t - x.BMJD) * 86400 - 69.184) < 0.2)
        if kind == "published" or kind in ("B", "R"):
            blue = x.RV_B.to_numpy()
            red = x.RV_R.to_numpy()
            eb = x.RV_B_error.to_numpy()
            er = x.RV_R_error.to_numpy()
            w = eb**-2 / (eb**-2 + er**-2)
            v = w * blue + (1 - w) * red
            err = np.maximum(1 / np.sqrt(eb**-2 + er**-2), abs(blue - red) * 0.5)
            if kind == "B":
                v, err = blue, eb
            if kind == "R":
                v, err = red, er
        else:
            raw = pd.read_csv(Z / "desi_lines.csv").set_index("exp").loc[x.EXPOSURE]
            assert np.all(raw.good)
            v = raw.v.to_numpy()
            err = raw.err.to_numpy()
            if kind == "blue":
                v = raw.omit0.to_numpy()
                err = np.maximum(
                    err, 1 / np.sqrt((raw[["e1", "e2", "e3"]].to_numpy() ** -2).sum(axis=1))
                )
            if kind == "red":
                v = raw.v0.to_numpy()
                err = raw.e0.to_numpy()
        a = pd.DataFrame(
            dict(
                t=t,
                s=x.EXPTIME.to_numpy(),
                v=v,
                e=np.hypot(err, floor),
                site="KITT",
                exp=x.EXPOSURE.to_numpy(),
            )
        )
        out = pd.concat([out, a], ignore_index=True)
    return out.sort_values("t").reset_index(drop=True)


def scan(data, oversample=24, bands=((18, 60), (60, 360))):
    lower = min(lo for lo, hi in bands)
    upper = max(hi for lo, hi in bands)
    t = (data.t.to_numpy() - 59276) * 1440
    v = data.v.to_numpy()
    w = data.e.to_numpy() ** -2
    inst = data.site.to_numpy()
    sets = [inst == k for k in sorted(set(inst))]
    s = data.s.to_numpy() / 60
    y = v.copy()
    for idx in sets:
        y[idx] -= np.average(v[idx], weights=w[idx])
    null = y @ (w * y)

    def evaluate(freq):
        ph = 2 * np.pi * freq[:, None] * t
        atten = np.sinc(freq[:, None] * s)
        c = atten * np.cos(ph)
        u = atten * np.sin(ph)
        for idx in sets:
            for f in (c, u):
                f[:, idx] -= ((f[:, idx] @ w[idx]) / w[idx].sum())[:, None]
        A = (c * c) @ w
        D = (c * u) @ w
        B = (u * u) @ w
        a = c @ (w * y)
        b = u @ (w * y)
        det = np.maximum(1e-24, A * B - D**2)
        m = (a * B - b * D) / det
        n = (b * A - a * D) / det
        return null - a * m - b * n, np.hypot(m, n)

    f = np.linspace(
        1 / upper, 1 / lower, max(10000, int(oversample * np.ptp(t) * (1 / lower - 1 / upper)) + 1)
    )
    chi, amp = np.concatenate(
        [np.array(evaluate(f[k : k + 8192])) for k in range(0, len(f), 8192)], axis=1
    )
    peaks = np.flatnonzero((chi <= np.r_[np.inf, chi[:-1]]) & (chi <= np.r_[chi[1:], np.inf]))

    def refine(i, low, high):
        sol = minimize_scalar(
            lambda u: evaluate(np.array([f[i] + u]))[0][0],
            bounds=(
                max(1 / high - f[i], -1 / np.ptp(t) / oversample),
                min(1 / low - f[i], 1 / np.ptp(t) / oversample),
            ),
            method="bounded",
            options={"xatol": 1e-14},
        )
        df = f[i] + sol.x
        return (float(1 / df), float(sol.fun), float(evaluate(np.array([df]))[1][0]))

    groups = []
    for low, high in bands:
        ids = peaks[(1 / f[peaks] >= low) & (1 / f[peaks] <= high)]
        rows = sorted(
            (refine(i, low, high) for i in ids[np.argsort(chi[ids])[:24]]), key=lambda r: r[1]
        )
        for p in (low, high):
            edge, amp = evaluate(np.array([1 / p]))
            if not rows or edge[0] < rows[0][1] - 1e-7:
                rows.insert(0, (float(p), float(edge[0]), float(amp[0])))
        groups.append(rows)
    return groups, float(null)


def design(d, p):
    f = 2 * np.pi * (d.t.to_numpy() - 59276) * 1440 / p
    return np.stack((np.cos(f), np.sin(f)), axis=1) * np.sinc(d.s.to_numpy() / 60 / p)[:, None]


def offsets(d):
    return (d.site.to_numpy()[:, None] == np.unique(d.site)).astype(float)


def estimate(d, p):
    """Local covariance, including unknown instrument levels. Period in minutes."""
    H = offsets(d)
    X = np.column_stack((design(d, p), H))
    e = d.e.to_numpy()
    v = d.v.to_numpy()
    coef = np.linalg.lstsq(X / e[:, None], v / e, rcond=None)[0]
    K = np.linalg.norm(coef[:2])
    h = 1e-7
    dp = (design(d, p + h) - design(d, p - h)) @ coef[:2] / (2 * h)
    D = np.column_stack((X, dp)) / e[:, None]
    cov = np.linalg.inv(D.T @ D)
    grad = coef[:2] / K
    phi = np.arctan2(coef[1], coef[0]) / (2 * np.pi)
    return dict(
        P=p,
        K=K,
        err_P=np.sqrt(cov[-1, -1]),
        err_K=np.sqrt(grad @ cov[:2, :2] @ grad),
        coef=coef,
        columns=["cos", "sin", *np.unique(d.site), "P"],
        cov=cov,
        phase_max=phi,
        model=X @ coef,
        phase=((d.t.to_numpy() - 59276) * 1440 / p - phi) % 1,
        chi2=np.sum(((v - X @ coef) / e) ** 2),
    )


def marginal(d, rate=48, night=0):
    """Restricted likelihood. Integrate Gaussian velocity quadratures analytically."""
    t = (d.t.to_numpy() - 59276) * 1440
    s = d.s.to_numpy() / 60
    y = d.v.to_numpy()
    H = offsets(d)
    nights = np.floor(d.t.to_numpy())
    C = np.diag(d.e.to_numpy() ** 2) + night**2 * (nights[:, None] == nights)

    def project(V):
        W = np.linalg.inv(V)
        A = W @ H
        R = H.T @ A
        M = W - A @ np.linalg.solve(R, A.T)
        return M, -0.5 * (y @ M @ y + np.linalg.slogdet(V)[1] + np.linalg.slogdet(R)[1])

    M, flat = project(C)

    def integral(freq):
        ph = 2 * np.pi * freq[:, None] * t
        scale = 200 * np.sinc(freq[:, None] * s)
        a = scale * np.cos(ph)
        b = scale * np.sin(ph)
        weighted_cos = a @ M
        r = b @ M
        A = 1 + (a * weighted_cos).sum(1)
        B = 1 + (b * r).sum(1)
        D = (b * weighted_cos).sum(1)
        m = weighted_cos @ y
        n = r @ y
        det = A * B - D**2
        return 0.5 * ((B * m * m + A * n * n - 2 * D * m * n) / det - np.log(det))

    # Unit prior mass in each broad period family. Log-uniform within each.
    odds = {}
    modes = {}
    for key, lo, hi in [("fast", 18, 60), ("intermediate", 60, 360), ("slow", 360, 2880)]:
        bins = int(np.ceil((1 / lo - 1 / hi) * np.ptp(t) * rate * (4 if key == "slow" else 1)))
        df = (1 / lo - 1 / hi) / bins
        freq = 1 / hi + (np.arange(bins) + 0.5) * df
        values = np.concatenate(
            [integral(freq[i : i + 8192]) for i in range(0, bins, 8192)]
        ) + np.log(df / freq / np.log(hi / lo))
        odds[key] = logsumexp(values)
        if key == "intermediate":
            per = 1 / freq
            for centre in [80.8545, 85.67927, 91.1164]:
                modes[str(centre)] = np.exp(
                    logsumexp(values[abs(per - centre) < 0.005]) - odds[key]
                )
    scatter = np.geomspace(10.0, 500.0, 513)
    jitter = np.array([project(C + np.eye(len(d)) * j**2)[1] - flat for j in scatter])
    odds["jitter"] = (
        np.log(np.trapezoid(np.exp(jitter - jitter.max())) / (len(scatter) - 1)) + jitter.max()
    )
    odds["constant"] = 0.0
    weights = {}
    for label, prior in [("equal", [1, 1, 1, 1, 1]), ("skeptical", [40, 1, 9, 49, 1])]:
        lpost = np.array(list(odds.values())) + np.log(prior)
        weights[label] = dict(zip(odds, np.exp(lpost - logsumexp(lpost))))
    return dict(log_BF=odds, prob=weights, within_intermediate=modes)
