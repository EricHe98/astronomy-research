"""Sensitivity to surface noise, alternative geometry and other bright giants."""

import numpy as np
import pandas as pd
from scipy.linalg import solve_triangular
from velocities import LONG, SHORT, CIRC, remove, season
from sky import (
    read,
    plate,
    profile,
    decor,
    fit,
    track,
    proj,
    fields,
    plates,
    relative,
)
from scipy.optimize import minimize
from scipy.optimize import brentq


def control():
    d = read()
    master = pd.read_csv(
        "comparison.csv.gz", dtype={"source_id": str, "transit_id": str}
    )
    noise = profile(d, plate(d), SHORT, 0)[0][2:5]

    def scores(e):
        e = e[e.n >= 3]
        L = decor(e, noise)
        H = plate(e)
        A = solve_triangular(L, H, lower=True)
        Y = solve_triangular(L, e.al.to_numpy(), lower=True)
        out = []
        for model in (SHORT, CIRC):
            Q = solve_triangular(L, 4.64 * track(e, model), lower=True)
            x = remove(A, Q)
            null = x @ Y / (x @ x)
            planted = x @ (Y + Q) / (x @ x)
            assert abs(planted - null - 1) < 1e-7
            out.extend([null, planted])
        return [len(e), np.mean(e.gate == 4), np.std(remove(H, e.al.to_numpy())), *out]

    s = np.array([scores(e) for _, e in master.groupby("source_id")])
    assert len(s) == 32
    y = scores(d)
    print(
        "control percentiles (N, gate4 share, RMS, E0/E1/C0/C1)",
        np.round(np.percentile(s, [0, 16, 50, 84, 100], axis=0), 3),
    )
    print("target", np.round(y, 3))
    for i in (3, 5):
        print(
            "predict less / false half / pass half",
            sum(s[:, i + 1] <= y[i]),
            sum(s[:, i] > 0.5),
            sum(s[:, i + 1] > 0.5),
        )
    scaled = 1 + s[:, [3, 5]] * y[2] / s[:, 2, None]
    print(
        "RMS-scaled minima", scaled.min(0), "noisier than target", sum(s[:, 2] > y[2])
    )
    return s


def properties(mode, pi=4.64):
    P, T, K, e, w = mode
    i, a = (146, 6.3) if e else (138, 7.1)
    axis = K * P * 86400 * np.sqrt(1 - e * e) / (2 * np.pi * 149597870.7)
    f = axis**3 / (P / 365.25) ** 2
    B = axis / np.sin(np.radians(i))
    mass = (a / pi) ** 3 / (P / 365.25) ** 2
    rate = B * pi / a
    gap = 4.37 / pi
    print(
        "f, a1, mas, total mass at measured orbit, M1, giant R",
        np.round([f, B, B * pi, mass, mass * (1 - rate), gap, gap * 215.03], 4),
    )
    for M in [1.5, 2, 3]:
        m2 = brentq(
            lambda x: (x * np.sin(np.radians(i))) ** 3 / (x + M) ** 2 - f, 0.001, 10
        )
        r = ((M + m2) * (P / 365.25) ** 2) ** (1 / 3)
        q = (M / m2) ** (1 / 3)
        roche = r * (1 - e) * 0.49 * q * q / (0.6 * q * q + np.log1p(q))
        print(
            "mass, inferred secondary, orbit mas, periastron lobe au, light for cancellation",
            np.round([M, m2, r * pi, roche, m2 / (m2 + M)], 3),
        )

    return f, B * pi, mass, gap


def sensitivity(d, m):
    A = plates(d)
    A["fields"] = np.column_stack((A["accel"], fields(d)))
    A["cubic + fields"] = np.column_stack((A["cubic"], fields(d)))
    r = d[d.nagis >= 3].copy()
    r["al"] = r.agis_al
    tests = [(key, d, H) for key, H in A.items()] + [("AGIS", r, plate(r))]
    u = d[d.nsupp >= 3].copy()
    u["al"] = u.supp_al
    tests.append(("supp flags", u, plate(u)))
    for col in ("bp_mag", "rp_mag"):
        e = d[d[col].notna()]
        tests.append(
            (
                col,
                e,
                np.column_stack(
                    (
                        plate(e),
                        proj(e)
                        * (10 ** (0.4 * (e[col].values - e[col].mean())))[:, None],
                    )
                ),
            )
        )
    ys = []
    for name, e, H in tests:
        b, L = profile(e, H, m, 0)
        full, M = profile(e, H, m, 1)
        free, _ = profile(e, H, m, None)
        ys.append([full[0] - b[0], *free[-2:]])
        print(name, np.round(ys[-1], 3))
    return np.array(ys)


def leave(d, m):
    H = plate(d)
    b, L = profile(d, H, m, 0)
    print("noise", b)
    print("full", profile(d, H, m, 1)[0])
    bfit = profile(d, H, m, None)[0]

    def jack(k):
        e = d[k]
        v = fit(e, plate(e), m, None, decor(e, b[2:5]), True)[0]
        return v[-1] / v[4]

    yr = season(d.t.values)
    v = np.array([jack(yr != j) for j in np.unique(yr)])
    f = np.array([(int(s) >> 15) & 1 for s in d.transit_id])
    print(
        "scale, covariance error, year error, range, two FOVs",
        np.round(
            [
                *bfit[-2:],
                v.std() * np.sqrt(len(v) - 1),
                min(v),
                max(v),
                jack(f == 0),
                jack(f == 1),
            ],
            4,
        ),
    )
    return v


def orientation(d, m):
    # Refit surface covariance in each model. H is held fixed except for the parallax column.
    i0, node0, di, do = (146, 337, 6, 8) if m[3] else (138, 347, 10, 7)
    H = plate(d)
    t = d.t.values
    p = proj(d)
    zero = profile(d, H, m, 0)[0][0]

    def move(v):
        inc, node, lag, amp = v
        axis = (
            m[2]
            * m[0]
            * 86400
            * np.sqrt(1 - m[3] ** 2)
            / (2 * np.pi * 149597870.7 * np.sin(np.radians(inc)))
        )
        X = np.column_stack(relative(t - lag * m[0], m, inc, node))
        return -axis * amp * np.sum(p * X, axis=1)

    def loss(v):
        G = H.copy()
        G[:, 4] += move(v[:4])
        L = decor(d, np.exp(v[4:]))
        return fit(d, G, m, 0, L) + 2 * np.log(np.diag(L)).sum() - zero

    bounds = list(np.log([[0.01, 3], [0.01, 4], [0.5, 1500]]))

    def run(geom, starts):
        vals = []
        for start in starts:
            f = minimize(
                loss,
                np.r_[*start, np.log([0.25, 0.8, 160])],
                bounds=geom + bounds,
                method="L-BFGS-B",
                options={"ftol": 1e-10, "maxiter": 500},
            )
            if f.success:
                vals.append((f.fun, *f.x[:4]))
        return min(vals)

    rows = []
    rows.append(
        run(
            [(i0 - di, i0 + di), (node0 - do, node0 + do), (-0.06, 0.06), (0.95, 1.05)],
            [(i0, node0, 0, 1)],
        )
    )
    rows.append(
        run([(i0, i0), (node0, node0), (0.15, 0.15), (1, 1)], [(i0, node0, 0.15, 1)])
    )
    rows.append(
        run(
            [(20, 160), (-720, 720), (0, 0), (1, 1)],
            [(90, k, 0, 1) for k in range(0, 360, 90)],
        )
    )
    print(
        "element box, delay, free orientation (delta cost, i, node, phase, scale)",
        np.round(rows, 3),
    )
    return np.array(rows)


def alternative(d, m, inc=90, node=24, lag=0):
    # Match the same giant RV with a different orientation of the relative orbit.
    t = d.t.values
    axis = (
        m[2]
        * m[0]
        * 86400
        * np.sqrt(1 - m[3] ** 2)
        / (2 * np.pi * 149597870.7 * np.sin(np.radians(inc)))
    )
    return -axis * np.sum(
        proj(d) * np.column_stack(relative(t - lag * m[0], m, inc, node)), axis=1
    )


def envelope(d, m):
    t = d.t.values
    A = plates(d)
    p = proj(d)
    G = 10 ** (0.4 * (d.g_mag.values - d.g_mag.mean())) - 1
    A["field drift"] = np.column_stack((A["accel"], fields(d)))
    A["joint nuisance"] = np.column_stack((A["cubic"], G[:, None] * p, fields(d)))
    for label, H in A.items():
        b, L = profile(d, H, m, 0)

        def loss(x):
            F = H.copy()
            F[:, 4] += x
            return profile(d, F, m, 0)[0][0] - b[0]

        print(
            label,
            "edge, flipped, lagged, printed",
            np.round(
                [
                    loss(alternative(d, m)),
                    loss(-alternative(d, m)),
                    loss(alternative(d, m, lag=0.15)),
                    loss(track(d, m)),
                ],
                2,
            ),
        )


def hipcheck():
    d = pd.read_csv("hip.csv")
    d["theta"] = np.rad2deg(np.arctan2(d.east, d.north))
    d["t"] = 51545.0 + 365.25 * (d.age - 8.75)
    p = d[["east", "north"]].values
    H = np.column_stack((p, p * d.age.values[:, None], d.par.values))
    w = 1 / np.hypot(d.err.to_numpy(), 0.7)
    y = d.res.values * w
    print(
        "HIP",
        len(d),
        len(d.rev.unique()),
        "revolutions, normal check",
        np.round(
            np.linalg.lstsq(H / d.err.values[:, None], d.res / d.err, rcond=None)[0], 4
        ),
    )
    out = []
    for A in (H, np.column_stack((H, p * d.age.values[:, None] ** 2))):
        a = w[:, None] * A
        for m in (SHORT, CIRC):
            for q in (track(d, m), alternative(d, m)):
                z = 4.64 * q * w

                def get(k):
                    r, x = remove(a[k], np.column_stack((y[k], z[k]))).T
                    return [
                        r @ r,
                        (r - x) @ (r - x),
                        r @ x / (x @ x),
                        1 / np.linalg.norm(x),
                    ]

                val = get(np.ones(len(z), bool))
                s = np.array([get(d.rev.values != v)[2] for v in d.rev.unique()])
                out.append(
                    [*val, np.std(s) * np.sqrt(len(s) - 1), np.min(s), np.max(s)]
                )
    print("HIP baseline and orbit, scale, error, rev JK and range", np.round(out, 3))
    return np.asarray(out)


def trials(d, ns=8192):
    """Conditional on each specified covariance. No refitting the jitter in the trials."""
    H = plate(d)
    rng = np.random.default_rng(9873)
    b, L = profile(d, H, SHORT, 0)
    n = len(d)
    u = rng.normal(size=(n, ns))
    stats = []
    for m in (SHORT, CIRC):
        f, V = profile(d, H, m, 1)
        X = solve_triangular(V, H, lower=True)
        q = solve_triangular(V, track(d, m), lower=True)
        A = np.column_stack((X, q))
        pinv = np.linalg.pinv(A)
        y = solve_triangular(V, d.al.to_numpy(), lower=True)

        def coeff(raw):
            z = pinv @ raw
            return z[-1] / z[4]

        s = coeff(y)
        planted = coeff(u + (X[:, 4] + q)[:, None] * f[5])
        blank = coeff(u + X[:, 4, None] * f[5])
        print(
            "fixed full-noise experiment",
            round(s, 3),
            sum(planted <= s),
            sum(planted > 0.5),
            sum(blank > 0.5),
            "of",
            ns,
        )
        stats.append([s, sum(planted <= s), sum(planted > 0.5), sum(blank > 0.5)])
    # A deliberately broad search extending beyond both printed binaries.
    B = solve_triangular(L, H, lower=True)
    P = np.linalg.qr(np.delete(B, 4, axis=1))[0]

    def residual(Y):
        return Y - P @ (P.T @ Y)

    a = residual(B[:, 4])
    D = np.column_stack(
        (solve_triangular(L, d.al.to_numpy(), lower=True), u + a[:, None] * b[5])
    )
    base = (a @ D) ** 2 / (a @ a)
    best = np.full(ns + 1, -np.inf)
    for m in (SHORT, CIRC):
        ang = np.radians(np.arange(0, 360, 4))
        for inc in np.arange(25, 156, 2.5):
            q = np.column_stack((alternative(d, m, inc, 0), alternative(d, m, inc, 90)))
            q = solve_triangular(L, q, lower=True)
            h = a[:, None] + residual(q) @ np.stack((np.cos(ang), np.sin(ang)))
            v = (h.T @ D) ** 2 / np.sum(h * h, axis=0)[:, None] - base
            best = np.maximum(best, np.max(v, axis=0))
    print(
        "free-orientation grid, fixed null noise", best[0], sum(best[1:] >= best[0]), ns
    )
    return np.array(stats), best


def accretion(d):
    """Post-hoc light-shift alternative at the changing wide-binary separation."""
    e = d.dropna(subset=["bp_mag", "rp_mag"]).copy()
    H = plate(e)
    f = 10 ** (-0.4 * (e.bp_mag - e.rp_mag).values)
    f = f / np.mean(f) - 1
    # 39.6 mas relative semimajor axis from speckle plus the spectroscopic model.
    wide = 39.6 * np.sum(
        proj(e) * np.column_stack(relative(e.t.values, LONG, 90, 24)), axis=1
    )
    G = np.column_stack((H, f * wide))
    a = profile(e, H, SHORT, 0)[0][0]
    b, L = profile(e, G, SHORT, 0)
    v, r, U = fit(e, G, SHORT, 0, L, True)
    print(
        "blue proxy alone",
        len(e),
        b[0] - a,
        v[-1],
        np.sqrt(U[-1, -1]),
        np.ptp(f * v[-1]),
    )
    for m in (SHORT, CIRC):
        for B in (H, G):
            z = B.copy()
            z[:, 4] += alternative(e, m)
            print(
                m[0],
                len(B.T),
                "edge & printed vs smooth",
                profile(e, z, m, 0)[0][0] - a,
                profile(e, B, m, 1)[0][0] - a,
            )


def visual(m, parallax=4.64):
    """Retrospective diagnostic. No published joint error ellipse in polar coordinates."""
    dates = np.array([53122.9, 53529.0, 53855.2])
    sep = np.array([7, 8, 6])
    pa = np.array([188, 356, 211])

    def cost(x, detail=False):
        inc, node, mass = x
        P, T, K, e, w = m
        f = (K * P * 86400 * np.sqrt(1 - e * e) / (2 * np.pi * 149597870.7)) ** 3 / (
            P / 365.25
        ) ** 2
        m2 = brentq(
            lambda r: (r * np.sin(np.radians(inc))) ** 3 / (mass + r) ** 2 - f,
            0.001,
            10,
        )
        axis = parallax * ((mass + m2) * (P / 365.25) ** 2) ** (1 / 3)
        east, north = relative(dates, m, inc, node)
        rho = axis * np.hypot(east, north)
        angle = np.rad2deg(np.arctan2(east, north)) % 360
        off = (angle - pa + 180) % 360 - 180
        r = (rho - sep) / np.where(rho > sep, [3, 3, 2], [2, 2, 1])
        z = off / np.where(off > 0, [37, 4, 37], [26, 4, 42])
        if detail:
            return np.r_[rho, angle]
        return r @ r + z @ z

    sols = []
    for start in ([90, 0, 2], [130, -10, 2], [75, 10, 2]):
        s = minimize(cost, start, bounds=[(25, 155), (-90, 90), (1.5, 3)])
        if s.success:
            sols.append(s)
    sol = min(sols, key=lambda h: h.fun)
    inc, node, M = sol.x
    d = read()
    H = plate(d)
    ref = profile(d, H, m, 0)[0][0]
    G = H.copy()
    G[:, 4] += alternative(d, m, inc, node)
    change = profile(d, G, m, 0)[0][0] - ref
    print(
        "visual with mass, PA, Gaia change",
        np.round(np.r_[sol.fun, sol.x, cost(sol.x, True), change], 3),
    )
    return sol.x, change
