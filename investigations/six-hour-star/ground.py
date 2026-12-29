"""Independent, signed predictions for ground and Gaia differences from TESS alone."""

from itertools import product
from model import np, ls, TAU, F, phi, PAB, scrub, clocks, forward, away, campaign, wave


def clock(x):
    d = clocks(scrub(x))
    t, a, b, e, c, q, s = d.T
    w = a + 1j * b
    ok = e < np.array([np.median(abs(w[s == i])) for i in s]) * 0.15
    g = campaign(s)
    points = []
    for i in range(4):
        m = ok & (g == i)
        points.append(
            [
                t[m].mean(),
                -np.angle(
                    np.mean(w[m] * np.exp(-1j * TAU * F * forward(t[m])[:, 0] / 86400))
                )
                / TAU,
            ]
        )
    return np.array(points)


def case(t, poly):
    return F * (t - forward(t)[:, 0] / 86400) + np.polyval(poly, (t - 2500) / 1000)


def indicators(d):
    return (d[:, None] == np.unique(d)).astype(float)


def control(t, cam, step=55):
    # Within seasons, fit camera offsets and first three harmonics of smooth orbital light
    return np.c_[indicators(cam + 10 * np.floor(t / step)), wave(t, 1 / PAB, 3)]


def phasefit(x):
    t, s = clock(x).T
    return np.polyfit((t - 2500) / 1000, s + [0, 0, 1, 1], 2)


def gt(x, z, step=40, ecl=None, base=4, group=20, interpret="standard", l=0):
    # Equal instrument treatment. Unweighted camera offset plus smooth orbital modulation.
    t, y, err, camera, ref = z.T.copy()
    p = phasefit(x)
    j = away(t)
    if ecl is not None:
        dt = phi(t - 0.25) - 0.36 * l
        dt = (dt + 0.5) % 1 - 0.5
        u = dt * PAB
        j = abs(u) < ecl
        # Adjust camera-dependent drifts from surrounding out-of-eclipse visits
        for c in np.unique(camera):
            k = (camera == c) & away(t)
            if k.sum() < 50:
                j[camera == c] = False
                continue
            for idx in np.flatnonzero((camera == c) & j):
                a = k & (abs(t - t[idx]) < step)
                if a.sum() < 6:
                    j[idx] = False
                    continue
                y[idx] -= np.median(y[a])
            # camera-specific zero
        B = np.c_[indicators(camera[j]), np.vander(u[j] / ecl, base + 1)[:, :-1]]
    else:
        B = control(t[j], camera[j], step)
    t = t[j]
    y = y[j]
    cam = camera[j]
    W = wave(case(t, p), 1, 2)
    X = np.c_[B, W]
    w = np.ones(len(t))
    for i in range(5):
        fit = ls(X * w[:, None], w * y)
        res = y - X @ fit
        if interpret == "ols":
            break
        sig = np.array(
            [max(0.8, np.median(abs(res[cam == c])) * 1.483) for c in np.unique(cam)]
        )
        sd = sig[np.searchsorted(np.unique(cam), cam)]
        w = 1 / sd / np.sqrt(np.maximum(1, abs(res) / sd / 2.5))
    M = np.linalg.pinv(X * w[:, None])[-4:] * w
    labels = np.floor(t / group)

    def errgroup(g):
        L = indicators(g)
        return np.sqrt(
            ((((M * res) @ L)) ** 2).sum(axis=1) * L.shape[1] / (L.shape[1] - 1)
        )

    return (
        int(j.sum()),
        len(np.unique(labels)),
        fit[-4:],
        errgroup(labels),
        errgroup(np.floor((t - 1190) / 365.25)),
        np.std(res),
    )


def counts(x, z, reps=4096):
    # One-sided projection of the predicted fundamental. Include every cycle slip
    # tried, even if its TESS fit misses badly. Preserve all nights in each block.
    p = clock(x)
    t, y, e, cam, ref = z[away(z[:, 0])].T
    B = control(t, cam, 40)
    Q = np.linalg.qr(B)[0]
    u = y - Q @ (Q.T @ y)
    sd = np.array([np.median(abs(u[cam == i])) * 1.483 for i in np.unique(cam)])[
        np.searchsorted(np.unique(cam), cam)
    ]
    w = 1 / sd / np.sqrt(np.maximum(1, abs(u) / sd / 2.5))
    Q = np.linalg.qr(B * w[:, None])[0]
    v = w * y - Q @ (Q.T @ (w * y))

    def center(U):
        X = w[:, None] * U
        return X - Q @ (Q.T @ X)

    tt = (p[:, 0] - 2500) / 1000
    k = np.array(list(product(np.arange(-2, 3), repeat=3)))
    num = np.c_[k[:, 0] * 0, np.cumsum(k, axis=1)] + [0, 0, 1, 1]
    ph = p[:, 1] + num
    poly = np.polyfit(tt, ph.T, 2).T
    fit = (np.vander(tt, 3) @ poly.T).T
    quad = np.sqrt(((ph - fit) ** 2).mean(axis=1))
    lin = np.sqrt(
        ((ph - (np.vander(tt, 2) @ np.polyfit(tt, ph.T, 1)).T) ** 2).mean(axis=1)
    )
    pred = center(np.array([np.cos(TAU * case(t, b)) for b in poly]).T)
    pred /= np.linalg.norm(pred, axis=0)
    score = v @ pred
    j = score.argmax()
    rng = np.random.default_rng(618)
    hits = []
    for days in (20, 60, 180):
        groups = indicators(np.floor((t - 1190) / days))
        X = (groups.T * v) @ pred
        null = rng.choice([-1, 1], size=(reps, len(X))) @ X
        hits.append(int((null.max(axis=1) >= score[j]).sum()))
    # A separate, free-phase linear search in the ground data.
    G = center(wave(case(t, phasefit(x)), 1))
    qgain = np.sum((G @ ls(G, v)) ** 2)
    f = np.linspace(-0.004, 0.004, 321)
    arg = TAU * (F * (t - forward(t)[:, 0] / 86400)[:, None] + (t - 2500)[:, None] * f)
    XX = center(np.cos(arg))
    YY = center(np.sin(arg))
    lgain = max(
        np.sum((U @ ls(U, v)) ** 2) for U in (np.c_[a, b] for a, b in zip(XX.T, YY.T))
    )
    return num[j], quad[j], lin.min(), hits, qgain, lgain


def gaiapairs(x, ga):
    t, g = ga.T
    a = np.where(away(t[1:]) & away(t[:-1]) & (np.diff(t) < 0.2))[0]
    w = np.diff(np.cos(TAU * case(t, phasefit(x))))[a]
    d = np.diff(1000 * g / np.median(g))[a]
    return (
        len(w),
        int((w * d > 0).sum()),
        np.corrcoef(w, d)[0, 1],
        np.sum(w * d) / (w @ w),
    )
