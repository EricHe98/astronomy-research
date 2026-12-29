from judge import *


def randoms(t, y, a, dy, ref, draws=2048):
    f, g, U, e, D = spectra(t, y, a, dy)
    near = abs(2 / f / ref - 1) < 0.03
    rng = np.random.default_rng(198162)
    # Treat nearby pointings in a six-hour group as correlated for wild flips.
    groups = np.cumsum(np.diff(t, prepend=t[0]) > 0.25)

    def peaks(Y):
        ans = []
        for i in range(0, Y.shape[1], 64):
            p = (U.reshape(-1, len(t)) @ Y[:, i : i + 64]).reshape(len(f), 2, -1)
            score = p[:, 0] ** 2 + p[:, 1] ** 2
            ans.append(
                np.vstack([score.max(0), score[near].max(0), f[score.argmax(0)]])
            )
        return np.hstack(ans)

    k = f[np.argmax(g)]
    full = rng.choice([-1, 1], size=(groups.max() + 1, draws))[groups]
    v = peaks(e[:, None] * full)
    exceed = int(np.sum(v[0] >= g.max()))
    print(
        "blind P",
        round(2 / k, 6),
        "gain",
        round(g.max(), 1),
        "local",
        round(g[near].max(), 1),
        "exceedances",
        (v[0] >= g.max()).sum(),
        (v[1] >= g[near].max()).sum(),
        len(np.unique(groups)),
    )
    counts = []
    for amp in [0.05, 0.15, 0.30, 0.45]:
        # Elongated body with a varying viewing phase and weak asymmetry.
        phase = 2 * np.pi * (t[:, None] / ref + rng.random((1, 256)))
        sine = np.cos(2 * phase) + 0.12 * np.cos(phase + 0.4) + 0.08 * np.sin(4 * phase)
        noise = e[:, None] * full[:, :256]
        v = peaks(noise + amp * 0.5 * sine / dy[:, None])
        counts.append(int(np.sum(abs(2 / v[2] / ref - 1) < 0.01)))
        print(amp, "recovered", np.sum(abs(2 / v[2] / ref - 1) < 0.01), flush=True)
    return 2 / k, exceed, counts


def implant_scores(m):
    d = combine(m, ids=LATE)
    p = read(1, m)["sine0"][0]
    base = X0(d, False) @ p[2:5]
    pred = forecast(m, d, "sine0", p) - base
    err = np.maximum(0.075, d[:, 5])
    j = 25 + 12 * m
    sc = []
    for angle in range(15, 360, 15):
        K = []
        Y = []
        raw = []
        for i in LATE:
            z = measurements(f"stats{i}")
            a = measurements(f"recover{i}")
            a = a[
                (a[:, 1] == m) & (a[:, 2] == angle) & (a[:, 5] < 2.25) & (a[:, 6] == 0)
            ]
            a = a[valid(z, j)[a[:, 0].astype(int)]]
            for k in np.flatnonzero(d[:, 14] == i):
                u = a[z[a[:, 0].astype(int), 16] == d[k, 7]]
                if len(u) < 2:
                    continue
                K.append(k)
                Y.append(-2.5 * np.log10(np.median(u[:, 3])))
                raw.append(-1.086 * np.median(u[:, 7]))
        if len(K) < len(d) * 0.7:
            continue
        K = np.array(K)
        X = colors(d[K])

        def gain(y):
            return fitloss(y, 0, err[K], X) - fitloss(y, pred[K], err[K], X)

        sc.append(
            [
                angle,
                len(K),
                gain((d[:, 1] - base)[K]),
                gain(np.array(Y)),
                gain(np.array(raw)),
            ]
        )
    a = np.array(sc)
    print(
        "controls",
        m,
        a.shape,
        "range",
        a.min(0).round(2),
        a.max(0).round(2),
        "beat",
        np.sum(a[:, 3] >= a[:, 2]),
        np.sum(a[:, 4] >= a[:, 2]),
    )
    return a


def exclusions(m):
    p = read(1, m)["sine0"][0]
    d = combine(m, ids=LATE)
    y = d[:, 1] - X0(d, False) @ p[2:5]
    x = sine(d[:, 0] - T0, 2 / p[1]) @ p[-2:]
    err = np.maximum(0.075, d[:, 5])
    G = np.cumsum(np.diff(d[:, 0], prepend=d[0, 0]) > 0.25)

    def by(mask):
        X = colors(d[mask])
        s = err[mask]
        y0 = y[mask]
        loss = lambda delta: fitloss(y0, delta, s, X)
        return loss(0) - loss(x[mask])

    keep = d[:, 2] > 0.25
    print(
        "no opposition",
        keep.sum(),
        round(by(keep), 2),
        "LOO",
        np.round(np.percentile([by(G != g) for g in np.unique(G)], [0, 100]), 2),
    )
    # At the same sampling and with the same signed forecast, inject residuals
    # drawn as whole training visits. Preserve the moon's real rotational scatter.
    train = combine(m, ids=IDS)
    e = train[:, 1] - X0(train, False) @ p[2:5]
    for i in IDS:
        z = train[:, 14] == i
        e[z] -= np.mean(e[z])
    weights = colors(d) / err[:, None]
    proj = np.eye(len(d)) - weights @ np.linalg.pinv(weights)
    v = proj @ (x / err)
    rng = np.random.default_rng(13528)
    nsim = 32768
    # Group common and independent noise tests use the same visit scatter.
    counts = []
    for ysim in (
        rng.choice(e, (G.max() + 1, nsim))[G],
        rng.normal(size=(G.max() + 1, nsim))[G] * err[:, None],
    ):
        counts.append(int(np.sum((v @ (ysim / err[:, None])) >= v @ (y / err))))
        print(
            "frozen amplitude projections",
            np.sum((v @ (ysim / err[:, None])) >= v @ (y / err)),
            "of",
            nsim,
        )
    return counts


def deep(m, d):
    t = d[:, 0] - T0
    w = 1 / np.maximum(0.075, d[:, 5])
    z = X0(d, True) * w[:, None]
    R = np.eye(len(t)) - z @ np.linalg.pinv(z)
    e = R @ (d[:, 1] * w)
    f = np.arange(0.3, 6, 1.0 / (8 * np.ptp(t)))

    def score(freq):
        g = np.exp(2j * np.pi * freq[:, None] * t) * w
        a, b = g.real @ R, g.imag @ R
        c = a @ e
        h = b @ e
        u, v, s = np.sum(a * a, 1), np.sum(b * b, 1), np.sum(a * b, 1)
        return (c * c * v + h * h * u - 2 * c * h * s) / (u * v - s * s)

    p = np.hstack([score(f[i : i + 2000]) for i in range(0, len(f), 2000)])
    ls = find_peaks(p, distance=6)[0]
    peaks = ls[p[ls].argsort()[::-1]]
    print(
        "broad",
        m,
        len(d),
        len(f),
        np.round(2 / f[peaks[:4]], 7),
        np.round(p[peaks[:4]], 2),
    )
    return 2 / f[peaks[0]], p[peaks[0]]


def rotate(m):
    """What if the *right* brightening frequency returned, but its phase reset?"""
    d = combine(m, ids=LATE)
    p = read(1, m)["sine0"][0]
    light = X0(d, False) @ p[2:5]
    sig = np.maximum(0.075, d[:, 5])
    x = sine(d[:, 0] - T0, 2 / p[1])
    n = 512
    phi = np.arange(n) * 2 * np.pi / n
    aa, bb = p[-2:]
    coeff = np.array(
        [aa * np.cos(phi) - bb * np.sin(phi), aa * np.sin(phi) + bb * np.cos(phi)]
    )
    gains = []
    for pid in LATE:
        ix = d[:, 14] == pid
        X = colors(d[ix]) / sig[ix, None]
        Z = np.eye(ix.sum()) - X @ np.linalg.pinv(X)
        y = Z @ ((d[ix, 1] - light[ix]) / sig[ix])
        model = Z @ (x[ix] / sig[ix, None]) @ coeff
        gains.append(2 * y @ model - np.sum(model**2, axis=0))
    a, b = gains
    values = a[:, None] + b[None, :]
    print(
        "phase alternatives, as good or better",
        (values >= values[0, 0] - 1.0e-10).sum(),
        values.size,
        "common shift",
        np.sum(values.diagonal() >= values[0, 0] - 1.0e-10),
        n,
        "best vs locked",
        values.max(),
        values[0, 0],
    )
    return np.mean(values >= values[0, 0] - 1.0e-10)


def cuts(m):
    j = 25 + 12 * m
    for kind in ("zeroDQ", "tight", "loose", "charon", "quadratic"):
        out = []
        p = read(1, m)["sine0"][0]
        for i in LATE:
            z = measurements(f"stats{i}")
            ap = measurements(f"ap{i}")
            for row in stats(i, m):
                good = valid(z, j, strict=kind == "zeroDQ") & (z[:, 16] == row[7])
                if kind == "charon":
                    good &= np.hypot(*z[:, 23:25].T) < 0.5
                if good.sum() < 2:
                    continue
                f = z[good, j + 4]
                a = ap[good, m, 1]
                if abs(2.5 * np.log10(max(0.01, np.median(1.04 * a / f)))) >= {
                    "tight": 0.08,
                    "loose": 0.2,
                }.get(kind, 0.14):
                    continue
                u = z[good]
                row[0] = u[:, 0].mean()
                if kind == "quadratic":
                    f = 1.04 * a
                row[1] = -2.5 * np.log10(
                    np.median(f * u[:, 18] / u[:, 17] * (u[:, 1] * u[:, 2] / 1000) ** 2)
                )
                out.append(row)
        d = np.array(out)
        err = np.maximum(0.075, d[:, 5])
        phase = X0(d, False) @ p[2:5]
        pred = forecast(m, d, "sine0", p)
        X = colors(d)
        dn = fitloss(d[:, 1], phase, err, X) - fitloss(d[:, 1], pred, err, X)
        print(kind, len(d), round(dn, 3))


def flat(m):
    d = combine(m, ids=LATE)
    u = combine(m)
    design = X0(u, False)
    w = 1 / np.maximum(0.05, u[:, 5])
    b = np.linalg.lstsq(design * w[:, None], u[:, 1] * w, rcond=None)[0]
    score = fitloss(d[:, 1], X0(d, False) @ b, np.maximum(0.075, d[:, 5]))
    print("constant surface with phase law, absolute cost", score)
    p = read(1, m)["sine0"][0]
    print(
        "brightness cycles beyond last training point",
        (np.array([d[0, 0], d[-1, 0]]) - u[-1, 0]) * 2 / p[1],
    )
    return score


def webbrank(m):
    data = measurements("other1658")
    d = external(1658, m, data)
    bands = np.array([r["filter"] for r in list_of([1658])])
    for model in ("sine0", "wobble0", "wobble1"):
        print(
            "Webb gains by band",
            model,
            [
                round(float(result(1658, m, d[bands == k], model)[5]), 3)
                for k in np.unique(bands)
            ],
        )
