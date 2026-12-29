"""Independent light curves, clustered uncertainty and checks of the competing clocks."""

import numpy as np

from modes import N, P, T, basis, dot, polar, project, solve


def observations(a, mask=0.06, clip=False):
    t, y, cam = a.copy()
    t -= T
    ok = abs((t / P + 0.5) % 1 - 0.5) > mask
    season = np.floor((t + 200) / 365.25)
    if clip:
        v = y[ok]
        dev = 1.4826 * np.median(abs(v - np.median(v)))
        y = np.clip(y, np.median(v) - 3 * dev, np.median(v) + 3 * dev)
    return t[ok], y[ok], cam[ok], season[ok]


def design(cam, season):
    x = np.column_stack([q[:, None] == np.unique(q) for q in (cam, season)]).astype(
        float
    )
    u, s, _ = np.linalg.svd(x, full_matrices=False)
    return u[:, s > s[0] * 1e-9]


def fit(data, f=N / P):
    t, y, cam, season = data
    return project(t, y, f, design(cam, season))


def scores(data, w, f=N / P, block=None):
    t, _y, _cam, season = data
    g, b, r, h = fit(data, f)
    z = solve(g, b)
    unit = w / np.linalg.norm(w, axis=1)[:, None]
    coeff = dot(z, unit)
    ids = season if block is None else np.floor(t / block)
    windows = np.unique(ids)
    drop = []
    for val in windows:
        ok = ids != val
        gg, bb, *_ = fit([d[ok] for d in data], f)
        drop.append(dot(solve(gg, bb), unit))
    jk = np.std(drop, axis=0) * np.sqrt(len(drop) - 1)
    # Direct signed projection after partialing out the orthogonal component
    # and the offsets. Preserve every observation in each block together.
    weight = np.einsum("kij,ij->ki", h, solve(g, unit)) / len(t)
    parts = np.array(
        [(weight[ids == id] * r[ids == id, None]).sum(0) for id in windows]
    )
    np.testing.assert_allclose(coeff, parts.sum(0), atol=1e-9)
    return np.c_[*polar(z), coeff, jk], parts


def independent(a, w, **options):
    d = observations(a, **options)
    res, annual = scores(d, w)
    fast, weekly = scores(d, w, block=7)
    rng = np.random.default_rng(761)
    count = np.zeros(len(w))
    for _ in range(32):
        null = rng.choice([-1, 1], (1024, len(weekly))) @ weekly
        count += (null >= res[:, 2] - 1e-10).sum(0)
    return np.c_[res, fast[:, 3], count], annual


def common_null(ind, w, block=7, bands=('g', 'G')):
    # Flip the same time blocks in g and G. The clocks and phases have been selected
    # in TESS. Repeating across all ten frequencies accounts for second looks.
    tot = {}
    for band in bands:
        d = observations(ind[band])
        ids = d[3] if block is None else np.floor(d[0] / block)
        _, p = scores(d, w, block=block)
        for k, v in zip(np.unique(ids), p, strict=True):
            tot[k] = tot.get(k, 0) + v / len(bands)
    a = np.stack(list(tot.values()))
    z = a / np.sqrt((a * a).sum(0))
    obs = z.sum(0)
    if block is None:
        from itertools import product

        null = np.array(list(product([-1, 1], repeat=len(a)))) @ z
    else:
        rng = np.random.default_rng(431)
        null = np.concatenate(
            [rng.choice([-1.0, 1.0], (1024, len(a))) @ z for _ in range(64)]
        )
    return (
        np.c_[
            a.sum(0),
            obs,
            (null >= obs - 1e-10).sum(0),
            (null.max(1)[:, None] >= obs - 1e-10).sum(0),
        ],
        len(a),
        len(null),
    )


def shape(t):
    # Free coefficients for equilibrium distortion, radial heating, projected
    # reflection, eccentric radial velocity and line-of-sight wind column.
    e = 0.695
    omega = np.deg2rad(286.8)
    inc = np.deg2rad(62.19)
    M = (t - 0.155) * 2 * np.pi / P
    E = M.copy()
    for _ in range(12):
        E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    f = np.arctan2(np.sqrt(1 - e**2) * np.sin(E), np.cos(E) - e)
    r = 1 - e * np.cos(E)
    c = np.sin(inc) * np.sin(f + omega)
    alpha = np.arccos(c)
    lambert = (np.sin(alpha) + (np.pi - alpha) * c) / np.pi
    return np.c_[
        (1 - 3 * c * c) / r**3,
        r**-3,
        r**-2,
        lambert / r**2,
        np.cos(f + omega),
        1 / r,
        alpha / (r * np.sin(alpha)),
    ]


def profile(data, freq, mask=0.06, ap=1, kind="basic", hours=0):
    # Simultaneously fit the other nine harmonics if requested, or
    # let the smooth orbital model vary freely from sector to sector.
    gs = []
    bs = []
    for a in data:
        dt = a[0] - T
        ok = abs((dt / P + 0.5) % 1 - 0.5) > mask
        t, y = dt[ok], a[ap, ok]
        x = np.c_[np.ones(len(t)), t - t.mean(), (t - t.mean()) ** 2]
        if kind == "wind":
            x = np.c_[x, shape(t)]
        if kind == "others":
            x = np.c_[x, basis(t, N[N != 27] / P).reshape(len(t), -1)]
        if hours:
            key = np.floor((t - t.min()) * 24 / hours).astype(int)
            x = (key[:, None] == np.unique(key)).astype(float)
        g, b, *_ = project(t, y, freq, x)
        gs.append(g)
        bs.append(b)
    return np.stack(gs), np.stack(bs)


def stability(data, **kw):
    g, b = profile(data, [27 / P], **kw)
    phase = solve(g.mean(0), b.mean(0))[0]
    amp, ang = polar(phase)
    changes = []
    for groups in [[(i,) for i in range(len(g))], [(0, 1), (2, 3), (4, 5), (6,), (7,)]]:
        z = []
        for j in groups:
            keep = np.ones(len(g), bool)
            keep[list(j)] = False
            z.append(solve(g[keep].mean(0), b[keep].mean(0))[0])
        an, ph = polar(np.array(z))
        changes.append(
            np.std([an, (ph - ang + 0.5) % 1 - 0.5], axis=1) * np.sqrt(len(z) - 1)
        )
    return np.array([amp, ang, *np.max(changes, axis=0)])


def spatial(a, im, w):
    t = a[0] - T
    delta = abs((t + 0.5 * P) % P - 0.5 * P)
    ok = delta > 0.06 * P
    y = im.reshape(len(t), -1).astype(float)
    depth = y[(delta > 0.45) & (delta < 0.78)].mean(0) - y[delta < 0.13].mean(0)
    x = np.c_[
        np.ones(len(t)), t - t.mean(), (t - t.mean()) ** 2, basis(t, 27 / P)[:, 0, :]
    ]
    wave = (w / np.linalg.norm(w)) @ np.linalg.lstsq(x[ok], y[ok], rcond=None)[0][-2:]
    return np.stack((depth, wave)).reshape((2, *im.shape[1:]))


def centers():
    import csv
    with open("visits.csv", newline="") as f:
        return {row["visit"]: np.array([[row["x"], row["y"]], [row["nx"], row["ny"]]],
                                       float) - [3, 4]
                for row in csv.DictReader(f) if row["visit"].startswith("S")}


def deblend(m):
    """Retrospective localization on the signed maps without fitting a new phase."""
    rows = []
    for key, xy in centers().items():
        eclipse, wave = m["D"+key[1:]]
        y, x = np.indices(wave.shape)
        for sigma in (.65, .9, 1.15):
            psfs = [np.exp(-.5 * ((x-j)**2 + (y-i)**2) / sigma**2) for j, i in xy]
            design = np.column_stack([p.ravel() for p in (x*0+1, x, y, *psfs)])
            loss, amp = np.linalg.lstsq(design, np.c_[eclipse.ravel(), wave.ravel()],
                                        rcond=None)[0][-2:].T
            rows.append([int(key[1:]), sigma, *loss, *amp])
    return np.array(rows)


def imagecheck(maps):
    d, v = maps
    i, j = np.unravel_index(d.argmax(), d.shape)
    y, x = np.indices(d.shape)
    mask = (x - j) ** 2 + (y - i) ** 2 <= 2
    a, b = d[mask], v[mask]
    return np.array(
        [np.corrcoef(a, b)[0, 1], a @ b / (a @ a), np.argmax(d) == np.argmax(v)]
    )


def peak(g, b, f):
    p = dot(solve(g, b), b)
    k = np.argmax(p)
    assert 0 < k < len(p) - 1
    a, c, d = p[k - 1 : k + 2]
    return f[k] + 0.5 * (a - d) / (a + d - 2 * c) * (f[1] - f[0])


def local_clock(data, opts=None):
    f = 27 / P + np.linspace(-0.00018, 0.00018, 91)
    g, b = profile(data, f, **(opts or {}))
    best = peak(g.mean(0), b.mean(0), f)
    subsets = []
    for groups in [[(k,) for k in range(8)], [(0, 1), (2, 3), (4, 5), (6,), (7,)]]:
        drop = np.array(
            [
                peak(np.delete(g, j, 0).mean(0), np.delete(b, j, 0).mean(0), f)
                for j in groups
            ]
        )
        subsets.append(drop.std() * np.sqrt(len(drop) - 1))
    return np.array([best, max(subsets), 27 / best, 27 * max(subsets) / best**2])


def fixed_rivals(early, a):
    """Transfer the same TESS amplitudes and phases to an outside survey, no refitting."""
    from modes import gain, train

    f0 = 27 / P
    f = np.array([f0, .85512, f0 - 1/365.25, f0 + 1/365.25, 1 - f0, 1 + f0])
    waves = train(early, f=f)
    data = observations(a)
    seasons = data[3]

    def compare(keep):
        g, b, *_ = fit([d[keep] for d in data], f)
        result = gain(g, b, waves)
        return np.column_stack([result, result[0] - result])

    base = compare(np.ones(len(seasons), bool))
    drop = np.array([compare(seasons != k) for k in np.unique(seasons)])
    error = np.std(drop[:, :, 1], axis=0) * np.sqrt(len(drop) - 1)
    return np.column_stack([f, base, error, drop[:, :, 1].min(0)])


def excise_arc(late, ind, w, fraction=.25):
    """Fit both quadratures again after excising a moving segment of the orbit."""
    f = [27 / P]
    wave = w[7] / np.linalg.norm(w[7])
    projected = []
    for angle in np.arange(128) / 128:
        def outside(t):
            return np.abs((t / P - angle + .5) % 1 - .5) >= fraction / 2

        row = []
        for a in late:
            t = a[0] - T
            ok = (abs((t / P + .5) % 1 - .5) > .06) & outside(t)
            x = t[ok] - t[ok].mean()
            g, b, *_ = project(t[ok], a[1, ok], f, np.c_[np.ones(len(x)), x, x*x])
            row.append(solve(g, b)[0] @ wave)
        for tag in ("G", "g", "V"):
            data = observations(ind[tag])
            keep = outside(data[0])
            g, b, *_ = fit([z[keep] for z in data], f)
            row.append(solve(g, b)[0] @ wave)
        projected.append(row)
    return np.array(projected)


def alternatives(data, ind):
    # Same clock in the three surveys. Allow each passband its own amplitude and phase.
    f = np.r_[
        27 / P,
        0.85512,
        27 / P - 1 / 365.25,
        27 / P + 1 / 365.25,
        27 / P - 1 / 730.5,
        27 / P + 1 / 730.5,
        1 - 27 / P,
        1 + 27 / P,
    ]
    g, b = profile(data, f)
    out = [f, dot(b.mean(0), solve(g.mean(0), b.mean(0)))]
    for k in ["G", "g", "V"]:
        u, v, *_ = fit(observations(ind[k]), f)
        out.append(dot(v, solve(u, v)))
    return np.column_stack(out)


def timing(data):
    from modes import eclipse

    out = []
    for ap, win in [(1, 0.65), (1, 0.40), (1, 0.50), (1, 0.85), (2, 0.65)]:
        fits = np.array([eclipse(a[0], a[ap], half=win) for a in data])
        t = fits[:, 0]
        E = np.rint((t - T) / P)
        oc = t - T - E * P
        slope, off = np.polyfit(E, oc, 1)
        groups = [(0, 1), (2, 3), (4, 5), (6,), (7,)]
        loo = [np.polyfit(np.delete(E, q), np.delete(oc, q), 1)[0] for q in groups]
        out.append(
            [ap, win, P + slope, np.std(loo) * 2, np.std(oc - off - E * slope) * 1440]
        )
    return np.array(out)


def neighbors(m, w):
    """Flag dates by the other stars alone. Each star contributes at most one value."""
    field = [m[str(k)] for k in m["stars"][1:]]
    a = m["G"]
    many = []
    for t in a[0]:
        points = []
        for z in field:
            use = np.abs(z[0] - t) < 0.002
            if use.any():
                points.append(np.median(z[1, use]))
        many.append([t, len(points), np.median(points)])
    cloud = np.array(many)
    bad = cloud[(cloud[:, 1] >= 10) & (abs(cloud[:, 2]) > 5)]
    result = []
    for v, cat in zip([a] + field, m["catalog"], strict=True):
        ok = np.all(abs(v[0, :, None] - bad[:, 0]) >= 0.002, axis=1)
        u = v[:, ok]
        before = scores(observations(v), w[7:8], [27 / P])[0][0, 2]
        after = scores(observations(u), w[7:8], [27 / P])[0][0, 2:]
        scale = 10 ** (-0.4 * (cat[2] - m["catalog"][0, 2]))
        result.append([*cat, before, *after, scale * after[0]])
    ok = np.all(abs(a[0, :, None] - bad[:, 0]) >= 0.002, axis=1)
    return np.array(result), bad, {"G": a[:, ok], "g": m["g"]}


def contrast(a, phase=0.33, minimum=12):
    # Post-eclipse contrast uses the later, quieter baseline only.
    t, y = a[:2]
    x = ((t - T) / P + 0.5) % 1 - 0.5
    if phase == 0.03:
        regions = [(x > 0.02) & (x < 0.04), (x > 0.06) & (x < 0.09)]
    else:
        u = (x - phase + 0.5) % 1 - 0.5
        regions = [abs(u) < 0.01, (u < -0.02) & (u > -0.04), (u > 0.02) & (u < 0.04)]
    if min(z.sum() for z in regions) < minimum:
        return np.nan
    return y[regions[0]].mean() - np.mean([y[z].mean() for z in regions[1:]])


def other_features(data, ind):
    # A matched set of comparison centers. These overlap and are descriptive.
    for k, a in enumerate(data):
        ref = np.array(
            [
                contrast(a, p)
                for p in np.arange(10, 91) * 0.01
                if abs(33 - 100 * p) > 4.01
            ]
        )
        b = contrast(a)
        print(
            k,
            "post, conjunction, comparison rank, usable",
            contrast(a, 0.03),
            b,
            (ref >= b).sum() if np.isfinite(b) else "-",
            np.isfinite(ref).sum(),
        )
    for label in ["g", "V", "G"]:
        a = ind[label]
        t, y, _cam = a
        e = abs(((t - T) / P + 0.5) % 1 - 0.5) < 0.01
        print(
            label,
            "eclipse n, mean, post, conjunction",
            e.sum(),
            y[e].mean() if e.any() else "-",
            contrast(a, 0.03, 3),
            contrast(a, 0.33, 3),
        )


def segments(data, w):
    """Test whether the signal is confined to one phase interval."""
    out = []
    for lo in 0.06 + 0.16 * np.arange(6):
        g = []
        b = []
        for a in data:
            t = a[0] - T
            ok = ((t / P) % 1 >= lo) & ((t / P) % 1 < min(0.94, lo + 0.16))
            if ok.sum() < 80:
                continue
            x = t[ok]
            G, B, *_ = project(x, a[1, ok], [27 / P], np.c_[x * 0 + 1, x - x.mean()])
            g.append(G)
            b.append(B)
        z = solve(np.mean(g, 0), np.mean(b, 0))[0]
        out.append([lo, len(g), *polar(z), ((b @ w[7]) > 0).sum()])
    return np.array(out)


def physical():
    # Orbit-averaged quadrupole forcing for m=+2. No stellar transfer function.
    E = np.arange(32768) * 2 * np.pi / 32768
    ratios = []
    for e in [0.688, 0.695, 0.702]:
        r = 1 - e * np.cos(E)
        f = np.arctan2(np.sqrt(1 - e * e) * np.sin(E), np.cos(E) - e)
        M = E - e * np.sin(E)
        drive = np.array(
            [abs((np.cos(2 * f - n * M) / r**2).mean()) for n in range(1, 61)]
        )
        ratios.append([e, drive.argmax() + 1, *(drive[[6, 26, 53]] / drive.max())])
    R = np.array([23.37, 14.28]) * 695700
    v = 2 * np.pi * R / (86400 * P / 27)
    breakup = np.sqrt(1.3271244e11 * np.array([93.2, 52.9]) / R)
    # Approximate spherical electron-scattering limit, using published L, M.
    gamma = 10.0**np.array([6.18, 6.02]) / (3.2e4 * np.array([93.2, 52.9]))
    return np.array(ratios), v, breakup, breakup * np.sqrt(1 - gamma)


def ground_feature(a, phase):
    def value(v):
        t, y, c = v
        q = design(c, np.floor((t - T + 200) / 365.25))
        return contrast([t, y - q @ (q.T @ y)], phase, 3)

    year = np.floor((a[0] - T + 200) / 365.25)
    delete = [value(a[:, year != i]) for i in np.unique(year)]
    return value(a), np.std(delete) * np.sqrt(len(delete) - 1)


def scan(data, m):
    from scipy.signal import find_peaks

    f = np.linspace(0.80, 0.90, 10001)
    power = []
    for fs in np.array_split(f, 100):
        g, b = profile(data, fs)
        vals = [dot(b.mean(0), solve(g.mean(0), b.mean(0)))]
        for k in ["g", "G", "V"]:
            u, v, *_ = fit(observations(m[k]), fs)
            vals.append(dot(v, solve(u, v)))
        power.append(vals)
    for series, row in zip(
        ["TESS", "g", "G", "V"], np.concatenate(power, axis=1), strict=True
    ):
        i = find_peaks(row, distance=15)[0]
        z = i[row[i].argsort()[-5:][::-1]]
        print(series, "frequency/day and power", np.c_[f[z], row[z]])


def outlook(data):
    # Next maximum nearest 2027 June 6, conditional on each choice of frequency.
    from modes import train

    anchor = 2461562.5 - 2457000 - T

    def predict(sample, freq=None):
        if freq is None:
            grid = 27 / P + np.linspace(-0.00018, 0.00018, 91)
            g, b = profile(sample, grid)
            freq = peak(g.mean(0), b.mean(0), grid)
        z = train(sample, f=[freq])[0]
        _a, ph = polar(z)
        return T + (round(freq * anchor - ph) + ph) / freq + 2457000

    forecast = []
    for sample, freq in [(data, 27 / P), (data, None), (data[:4], 0.85512)]:
        groups = [(0, 1), (2, 3), (4, 5), (6,), (7,)][: 5 if len(sample) == 8 else 2]
        dates = [
            predict([a for j, a in enumerate(sample) if j not in omit], freq)
            for omit in groups
        ]
        mean_date = predict(sample, freq)
        scale = 24 * np.std(dates) * np.sqrt(len(dates) - 1)
        print("June 2027", freq, mean_date, "delete-campaign hours", scale)
        forecast.append([mean_date, scale])
    return np.array(forecast)
