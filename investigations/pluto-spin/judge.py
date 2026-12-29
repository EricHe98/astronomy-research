from forecast import *


def compare(which, m, d, mode="main", floor=0.075, detail=False):
    pars = read(which, m)
    keys = [f"{int(row[14])}.{int(row[7])}" for row in d]
    y = d[:, 1].copy()
    err = np.maximum(d[:, 5], floor)
    if mode == "wide":
        y += d[:, 15]
    X = colors(d)
    g = np.cumsum(np.diff(d[:, 0], prepend=d[0, 0]) > 0.25)
    ids = np.unique(d[:, 14])
    base = {}
    if detail:
        print("moon", m, "test", which, "trials", len(d), np.bincount(g))
    for name, (p, locked) in pars.items():
        pred = forecast(m, d, name, p)
        pts = np.array([locked[key] for key in keys])
        q = [
            fitloss(y[sel], pred[sel], err[sel])
            for i in ids
            if (sel := d[:, 14] == i).any()
        ]
        centered = fitloss(y, pred, err, X[:, : len(ids)])
        score = fitloss(y, pred, err, X)
        light = X0(d, False) @ (p[2:5] if name.startswith("sine") else p[8:])
        s, power, gain, n, den = (
            projection(pred - light, y - light, err, g, X)
            if len(d) > X.shape[1]
            else [np.nan] * 5
        )
        base[name] = np.r_[
            q, sum(q), centered, score, s, power, gain, n, den, np.max(abs(pred - pts))
        ]
        if detail:
            print(name, *np.round(base[name], 3))
    return base


def diagnose(which, m, d):
    pars = read(which, m)
    p = pars["sine0"][0]
    q = 2 / p[1]
    for i in np.unique(d[:, 14]):
        t, y, ang, _, _, sig = d[d[:, 14] == i].T[:6]
        sig = np.maximum(0.075, sig)
        y = y - X0(d[d[:, 14] == i], False) @ p[2:5]
        if len(y) < 5:
            continue
        X = np.column_stack([np.ones(len(t)), ang, sine(t - T0, q)])
        a = X / sig[:, None]
        cov = np.linalg.inv(a.T @ a)
        cf = cov @ (a.T @ (y / sig))
        phase = np.angle(complex(*cf[2:]) / complex(*p[-2:])) / (2 * np.pi)
        print(
            i,
            "n",
            len(y),
            "amplitudes and phase offset",
            np.round([np.linalg.norm(p[-2:]), np.linalg.norm(cf[2:]), phase], 4),
            "free chi, base",
            np.round([fitloss(y, 0, sig, X), fitloss(y, 0, sig, X[:, :2])], 2),
        )


def examine(which, ids):
    for m in (0, 1):
        d = combine(m, ids=ids)
        compare(which, m, d, detail=True)
        diagnose(which, m, d)
        for mode in ["wide", "ap", "all", "low", "high"]:
            dx = combine(m, 5 if mode == "ap" else 4, ids, mode != "all")
            b = compare(
                which, m, dx, mode, {"low": 0.05, "high": 0.10}.get(mode, 0.075)
            )
            print(
                mode,
                len(dx),
                "sine gain, fixed vs wobble",
                b["sine0"][-4].round(1),
                np.round((b["fixed0"] - b["wobble0"])[: len(ids) + 2], 2),
            )


def external(pid, m, records, k=23):
    # k=23 corresponds to 1.9 pixel forced, 22/24 narrower/wider.
    z = records[records[:, 17] == m]
    rows = []
    for g in np.unique(z[:, 16]):
        sel = z[:, 16] == g
        a = z[sel]
        old = pid == 10786
        # Remove bad pointing and localized extreme cosmic rays, no phase gate.
        ok = (np.linalg.norm(a[:, 18:20], axis=1) < 1.5) & np.isfinite(a[:, k])
        if old:
            ok &= np.linalg.norm(a[:, 20:22] - [0.30, 0.35], axis=1) < 1.8
        else:
            ok &= np.linalg.norm(a[:, 20:22], axis=1) < 1.25
        a = a[ok]
        if len(a) < (3 if old else 1):
            continue
        q = a[:, k] * (a[:, 1] * a[:, 2] / 1000) ** 2
        med = np.median(q)
        if med <= 0:
            continue
        err = np.median(abs(q - med)) * 1.4826 * 1.253 / np.sqrt(len(q))
        ctrls = a[:, 34:] * ((a[:, 1] * a[:, 2] / 1000) ** 2)[:, None]
        eligible = np.isfinite(ctrls).sum(0) >= max(1, len(a) // 2)
        sky = np.nanmedian(ctrls[:, eligible], axis=0)
        floor = 1.4826 * np.median(abs(sky - np.median(sky)))
        u = np.mean(a, axis=0)
        rows.append(
            np.r_[
                u[0],
                -2.5 * np.log10(med),
                u[3],
                1.086 * err / med,
                1.086 * floor / med,
                max(0.075, 1.086 * max(err, floor) / med),
                len(q),
                g,
                u[4:10],
                pid,
                0.0,
            ]
        )
    return np.array(rows)


def result(pid, m, d, model="sine0", details=False):
    p = read(2, m)[model][0]
    y = forecast(m, d, model, p)
    phase = X0(d, False) @ (p[2:5] if model.startswith("sine") else p[8:])
    if pid == 10786:
        X = np.c_[np.ones(len(d)), d[:, 2]]
    elif pid == 1658:
        labels = np.array([v["filter"] for v in list_of([1658])])[d[:, 7].astype(int)]
        X = (labels[:, None] == np.unique(labels)) * 1.0
    else:
        X = np.ones((len(d), 1))
    sig = d[:, 5]
    sig = np.maximum(sig, 0.075)
    obs = d[:, 1]
    loss = fitloss(obs, y, sig, X)
    null = fitloss(obs, phase, sig, X)
    groups = np.cumsum(np.diff(d[:, 0], prepend=d[0, 0]) > 0.25)
    out = projection(y - phase, obs - phase, sig, groups, X)
    if details:
        print(
            "extra",
            pid,
            m,
            len(d),
            "mean err",
            sig.mean().round(3),
            model,
            "null,score, scale, power, gain, flips",
            np.round([null, loss, *out], 3),
        )
        W = X / sig[:, None]
        Z = np.eye(len(d)) - X @ np.linalg.pinv(W) / sig
        print(np.c_[d[:, 7], d[:, 6], sig, Z @ (obs - phase), Z @ (y - phase)].round(3))
    return np.r_[len(d), null, loss, *out]


def inspect(pid, a):
    for m in [0, 1]:
        d = external(pid, m, a)
        result(pid, m, d, details=True)
        for k in (22, 24, 27, 31):
            dd = external(pid, m, a, k)
            print("col", k, np.round(result(pid, m, dd)[:6], 3))


from scipy.stats import t as student


def test(d, x, y, sig, X):
    W = X / sig[:, None]
    Z = np.eye(len(y)) - W @ np.linalg.pinv(W)
    r = Z @ (y / sig)
    v = Z @ (x / sig)
    b = v @ r / (v @ v)
    frac = (r - v * b) @ (r - v * b)
    dof = len(y) - np.linalg.matrix_rank(W) - 1
    scatter = np.sqrt(frac / dof)
    g = np.cumsum(np.diff(d[:, 0], prepend=d[0, 0]) > 0.25)
    s, power, gain, n, draws = projection(x, y, sig, g, X)
    return np.array(
        [
            len(y),
            dof,
            r @ r,
            frac,
            power,
            gain,
            b,
            1 / np.sqrt(power),
            b * np.sqrt(power),
            student.sf(b * np.sqrt(power) / scatter, dof),
            n,
            draws,
        ]
    )


def sensitivity(m, d, which=1):
    p = read(which, m)["sine0"][0]
    y = d[:, 1]
    err = np.maximum(0.075, d[:, 5])
    X = colors(d)
    z = X0(d, False)
    light = z @ p[2:5]
    pred = forecast(m, d, "sine0", p) - light
    n = X.shape[1] // 2
    for name, L, tm in [
        ("full", X, y - light),
        ("joint", np.c_[X, z[:, 1]], y),
        ("free", np.c_[X, X[:, :n] * z[:, 1, None]], y),
        ("simple", X, y),
        ("mean", X[:, :n], y - light),
    ]:
        print(name, np.round(test(d, pred, tm, err, L), 4))
    for i in np.unique(d[:, 14]):
        k = d[:, 14] == i
        if k.sum() > 4:
            print(
                int(i),
                np.round(test(d[k], pred[k], (y - light)[k], err[k], colors(d[k])), 4),
            )


"""Retrospective checks of period errors and alternative waveforms."""
from scipy.optimize import minimize_scalar, least_squares


def variable(d, period, drift=False, season=True, surface=False):
    # Local phase curvature, in brightness cycles per (1000 d)^2.
    t = d[:, 0] - T0
    w = 1 / np.maximum(0.075, d[:, 5])
    y = d[:, 1] * w
    X = X0(d, season)

    def calc(q):
        u = t / 1000
        a = 2 * np.pi * (t * 2 / period + q[0] * u + q[1] * u * u)
        x = np.c_[X, np.cos(a), np.sin(a)]
        if surface:
            x = np.c_[x, np.cos(a / 2), np.sin(a / 2), np.cos(a * 2), np.sin(a * 2)]
        x = x * w[:, None]
        cf = np.linalg.lstsq(x, y, rcond=None)[0]
        return y - x @ cf

    def loss(u):
        return calc([float(u[0]), float(u[1]) if drift else 0.0])

    solutions = [
        least_squares(
            loss, [0.0, v] if drift else [0.0], bounds=(-0.6, 0.6), diff_step=None
        )
        for v in ([-0.23, -0.11, 0, 0.11, 0.23] if drift else [0.0])
    ]
    fit = min(solutions, key=lambda x: x.cost)
    new = 2 / (2 / period + fit.x[0] / 1000)
    df = np.sqrt(np.diag(np.linalg.inv(fit.jac.T @ fit.jac)))
    return np.r_[
        fit.cost * 2,
        new,
        df[0] * new**2 / 2000,
        fit.x[-1] if drift else 0.0,
        df[-1] if drift else 0.0,
    ]


def bounds(m, d, which=2):
    p = read(which, m)["sine0"][0]
    q = p[1]
    for season in (False, True):
        a = variable(d, q, season=season)
        b = variable(d, q, True, season)
        c = variable(d, q, False, season, True)
        jack = np.array(
            [
                variable(d[d[:, 14] != pid], q, season=season)
                for pid in np.unique(d[:, 14])
            ]
        )
        err = jack[:, 1].std() * np.sqrt(len(jack) - 1)
        print(
            "season",
            season,
            "P, internal, delete sd, range",
            np.round([a[1], a[2], err, min(jack[:, 1]), max(jack[:, 1])], 9),
        )
        print(
            "wave, drift, surface",
            np.round([a[0], b[0], c[0]], 2),
            "curvature",
            b[3:].round(5),
            "other wave P",
            round(c[1], 8),
        )
        print(
            "period derivative and internal scale, s/s",
            (-b[3] * b[1] ** 2 / 1e6, b[4] * b[1] ** 2 / 1e6),
        )


def both(na, hy, which):
    def index(d):
        return {(row[14], row[7]): row for row in d}

    t, u = index(na), index(hy)
    keys = sorted(t.keys() & u.keys(), key=lambda k: t[k][0])
    a, b = (np.array([x[k] for k in keys]) for x in (t, u))
    X = colors(a)
    diff = []
    light = []
    for m, d in enumerate([a, b]):
        p = read(which, m)["sine0"][0]
        model = forecast(m, d, "sine0", p)
        base = X0(d, False) @ p[2:5]
        light.append(d[:, 1] - base)
        diff.append(model - base)
    x, y = diff
    obs = light[0] - light[1]
    err = np.hypot(np.maximum(0.075, a[:, 5]), np.maximum(0.075, b[:, 5]))
    losses = [fitloss(obs, k, err, X) for k in [0, x, -y, x - y, y - x]]
    W = np.c_[X, x, -y] / err[:, None]
    cf = np.linalg.lstsq(W, obs / err, rcond=None)[0]
    sigma = np.sqrt(np.linalg.inv(W.T @ W).diagonal())
    print(
        "difference",
        len(a),
        np.round(losses, 2),
        "scales",
        cf[-2:].round(3),
        sigma[-2:].round(3),
    )
    return losses, cf[-2:], sigma[-2:]


def alternate():
    # A different Hydra pole sense, consistent with the later resolved shape solution.
    m = 1
    old = NORM[m].copy()
    beta = BETA[m]
    try:
        NORM[m] *= -1
        BETA[m] = np.pi - BETA[m]
        d = combine(m)
        val = combine(m, ids=LATE)
        for free in [False, True]:
            fit = calculate(m, d, free)
            p = fit[0]
            y = forecast(m, val, "physical", p)
            score = fitloss(val[:, 1], y, np.maximum(0.075, val[:, 5]))
            print("Hydra mirror", free, np.round(p[:8], 6), round(score, 2), flush=True)
    finally:
        NORM[m] = old
        BETA[m] = beta


def seasonal(m, d, p):
    # Remove phase law. One fitted brightness zero point and two harmonic
    # coefficients per season. At least six visits before attempting a phase.
    for i in np.unique(d[:, 14]):
        u = d[d[:, 14] == i]
        if len(u) < 6:
            continue
        a = np.column_stack([np.ones(len(u)), sine(u[:, 0] - T0, 2 / p[1])])
        signal = u[:, 1] - X0(u, False) @ p[2:5]
        f = np.linalg.lstsq(a, signal, rcond=None)[0]
        x = complex(*f[1:]) / complex(*p[-2:])
        phase = np.angle(x) / (2 * np.pi)
        r = signal - a @ f
        s = np.linalg.inv(a.T @ a) * max(0.075**2, r @ r / (len(r) - 3))
        g = np.array([-f[2], f[1]]) / (np.linalg.norm(f[1:]) ** 2 * 2 * np.pi)
        e = np.sqrt(g @ s[1:, 1:] @ g)
        print(
            i,
            len(u),
            int(u[:, 0].mean()),
            np.round(
                [
                    *f,
                    np.linalg.norm(f[1:]),
                    phase,
                    e,
                    np.std(r),
                    np.std(signal - a[:, 1:] @ p[-2:]),
                ],
                3,
            ),
        )


def ledger():
    """Human-readable view of the per-frame archive, one row per group and moon."""
    out = io.StringIO()
    w = csv.writer(out, lineterminator="\n")
    w.writerow(
        [
            "proposal",
            "group",
            "moon",
            "available",
            "accepted",
            "decision",
            "emission_mjd_tdb",
            "alpha_deg",
            "mag",
            "within_mag",
            "control_mag",
            "aperture_delta_mag",
            "fixed_wave_mag",
            "fixed_pole_mag",
            "precession_mag",
        ]
    )
    for pid in IDS + LATE + LAST:
        z = measurements(f"stats{pid}")
        which = 1 if pid in LATE else 2 if pid in LAST else None
        for m in [0, 1]:
            mask = valid(z, 25 + 12 * m)
            by_group = {int(v[7]): v for v in stats(pid, m)}
            for g in np.unique(z[:, 16]):
                k = z[:, 16] == g
                accepted = int(mask[k].sum())
                head = [pid, int(g), ["Nix", "Hydra"][m], int(k.sum()), accepted]
                if int(g) not in by_group:
                    w.writerow(
                        head
                        + ["few_frames" if accepted < 2 else "few_controls"]
                        + [""] * 9
                    )
                    continue
                v = by_group[int(g)]
                diag = [v[0], v[2], v[1], v[3], v[4], v[15]]
                decision = "keep" if abs(v[15]) < 0.14 else "concentration"
                pred = [""] * 3
                if which:
                    params = read(which, m)
                    pred = [
                        f"{forecast(m,v[None,:],model,params[model][0])[0]:.6f}"
                        for model in ["sine0", "fixed0", "wobble0"]
                    ]
                w.writerow(head + [decision] + [f"{x:.7f}" for x in diag] + pred)
    return out.getvalue()
