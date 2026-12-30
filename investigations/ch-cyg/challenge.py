"""Sensitivity to surface noise, alternative geometry and other bright giants."""

from sky import (
    np,
    pd,
    read,
    plate,
    profile,
    decor,
    fit,
    track,
    proj,
    fields,
    plates,
    solve_triangular,
    relative,
    season,
    remove,
    SHORT,
    CIRC,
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
        "f, a1, mas, min mtot at measured orbit, M1, giant R",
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


def sensitivity(d, m):
    A = plates(d)
    A["fields"] = np.column_stack((A["accel"], fields(d)))
    A["cubic + fields"] = np.column_stack((A["cubic"], fields(d)))
    r = d[d.nagis >= 3].copy()
    r["al"] = r.agis_al
    tests = [(key, d, H) for key, H in A.items()] + [("AGIS", r, plate(r))]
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
