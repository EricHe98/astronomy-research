"""Retrospective calibrations of the fixed profiles, including an adversarial illumination wave."""

from measure import *

KEYS = [("02", "16"), ("14", "24")]
MATCH = [8.0, 12.0]


def load():
    with np.load(ROOT / "profiles.npz", allow_pickle=False) as f:
        return {k: f[k] for k in f.files}


def clean(v):
    v = v.astype(float).copy()
    for row in v:
        ok = np.isfinite(row)
        row[:] = np.interp(R, R[ok], row[ok])
    return v


def bandpass(v, **kw):
    return texture(v[:, None, :], **kw)


def table(d, a, b, **kw):
    x, u, v = d["m" + a]
    z = bandpass(x, **kw)
    diff = bandpass(u, **kw) - bandpass(v, **kw)
    y = bandpass(d["m" + b][0], **kw)
    cov = np.minimum(d["c" + a], d["c" + b])
    rows = []
    for j, (lo, hi) in enumerate(BANDS):
        sel = (R >= lo) & (R < hi)
        q = 2 * z[:, sel].std(axis=1) / diff[:, sel].std(axis=1)
        dx, cc, _ = score(z, y, lo, hi)
        rows.append(
            pd.DataFrame(
                dict(
                    low=lo,
                    pa=PA,
                    off=DIR,
                    speed=dx / (epoch(b) - epoch(a)),
                    q=q,
                    cov=cov[j],
                    cc=cc,
                )
            )
        )
    return pd.concat(rows, ignore_index=True)


def matched(p):
    keep = [p.loc[p.low == b, "valid"].to_numpy() for b in MATCH]
    return np.vstack(keep)


def summary(v, valid):
    # (..., two bands, 18 opposed pairs)
    v = np.where(valid, v, np.nan)
    beam, waist, allsky = [
        np.nanmedian(v[..., sel], axis=-1).mean(axis=-1)
        for sel in [DIR[:18] <= 20, DIR[:18] >= 60, np.ones(18, bool)]
    ]
    keep = np.all(valid, axis=-2)
    grad = np.nanmedian(np.where(keep, v[..., 1, :] - v[..., 0, :], np.nan), axis=-1)
    return np.stack([beam, waist, waist - beam, allsky, grad], axis=-1)


def compare(x, y, valid, dt):
    shifts = np.array([score(x, y, b, b + 4)[0] for b in MATCH])
    return summary((shifts[:, :18] + shifts[:, 18:]) / (2 * dt), valid)


def analyzer_tests(d, a, b):
    v = matched(opposed(table(d, a, b)))
    dt = epoch(b) - epoch(a)
    f = lambda k, j: bandpass(d["m" + k][0] if j is None else d[f"a{k}{j}"])
    pairs = [(i, j) for i in (range(3) if a == "02" else [None]) for j in range(3)]
    separate = np.array([compare(f(a, i), f(b, j), v, dt) for i, j in pairs])
    same = np.array(
        [
            compare(f(k, i), f(k, j), v, dt)
            for k in [a, b]
            if k != "14"
            for i in range(3)
            for j in range(i + 1, 3)
        ]
    )
    return separate, same


def synth(d, a, b, n=64):
    # No best-fit speeds/profile templates are used to build the moving sky.
    # The smooth expansion stress has the same local speed as the data at 12".
    dt = epoch(b) - epoch(a)
    rng = np.random.default_rng(2688 + int(a))
    valid = matched(opposed(table(d, a, b)))
    base = clean(d["m" + a][0])
    first = bandpass(base)
    ref, even, odd = map(clean, d["m" + b])
    noise = (even - odd) / 2
    noise -= gaussian_filter1d(noise, 18, axis=1)
    noise *= (np.std(first, axis=1) / np.std(bandpass(ref), axis=1))[:, None]
    # Preserve angular coherence over 30-degree blocks. Circularly shift the residual train in radius.
    uv = np.deg2rad(PA)
    xy = np.c_[np.sin(uv), np.cos(uv)]
    out = []
    for i in range(n + 1):
        if i == 0:
            blur, err, illum, scatter = 0, np.zeros(len(PA)), 1, 0
        else:
            blur = rng.uniform(0.6, 2.2)
            err = xy @ rng.normal(0, 10, 2) + rng.normal(0, 4) * np.cos(
                2 * uv + rng.uniform(0, 2 * np.pi)
            )
            phase = rng.uniform(0, 2 * np.pi, 12).repeat(3)
            wave = rng.uniform(2, 5, 12).repeat(3)
            illum = 1 + 0.20 * np.sin(2 * np.pi * R / wave[:, None] + phase[:, None])
            offset = rng.integers(-120, 121, 12).repeat(3)
            scatter = np.take_along_axis(
                noise, np.arange(len(R))[None, :] - abs(offset[:, None]), axis=1
            )
            scatter *= rng.choice([-1, 1], size=12).repeat(3)[:, None]
        trial = []
        for speed, grad, stretch in [
            (0, 0, 0),
            (5.28, 0, 0),
            (10.53, 0, 0),
            (5.28, 6, 0),
            (0, 0, 0.5),
        ]:
            delta = dt * (speed + grad * np.sin(np.deg2rad(DIR)) ** 2) + err
            rad = (R - delta[:, None] * 0.001) / (1 + stretch * dt * 0.001)
            moved = np.stack([np.interp(r, R, y) for r, y in zip(rad, base)])
            if blur:
                moved = gaussian_filter1d(moved, blur, axis=1)
            y = bandpass(illum * moved + scatter)
            trial.append(compare(first, y, valid, dt))
        out.append(trial)
    return np.array(out)


def logtest(d, a, b, lo):
    """A flat log ratio, allowing an arbitrary dipole. Not a replication of visual flattening."""
    with np.errstate(invalid="ignore", divide="ignore"):
        p = opposed(table(d, a, b))
    valid = p.loc[p.low == lo, "valid"].values
    hi = 8 if lo == 6 else lo + 4
    radii = np.where((R >= lo) & (R < hi))[0]
    # Linear interpolation of the log-profile residual. No fitted normalisation by sector RMS.
    la, lb = [bandpass(np.log(np.maximum(0.005, d["m" + k][0]))) for k in [a, b]]
    on = np.r_[valid, valid]
    z = la[on][:, radii]
    shifts = np.arange(-240, 401, 2)
    losses = []
    for s in shifts:
        i, f = divmod(s, 20)
        pred = lb[on][:, radii + i] * (1 - f / 20) + lb[on][:, radii + i + 1] * (f / 20)
        losses.append(np.mean((z - pred) ** 2, axis=1))
    grid = np.asarray(losses).T
    dir = np.deg2rad(PA[on])
    # Common motion in mas, east and north errors in mas.
    u = np.arange(-80, 81, 4)
    xx, yy = np.meshgrid(u, u)
    dip = xx.ravel()[:, None] * np.sin(dir) + yy.ravel()[:, None] * np.cos(dir)
    delta = np.arange(-50, 211, 2)
    j = np.arange(len(dir))
    f = np.rint(dip / 2).astype(int)
    curves = np.array([np.mean(grid[j, f + (m + 240) // 2], axis=1) for m in delta])
    k, l = np.unravel_index(curves.argmin(), curves.shape)
    return np.array(
        [
            valid.sum(),
            delta[k],
            xx.ravel()[l],
            yy.ravel()[l],
            delta[k] / (epoch(b) - epoch(a)),
            delta[curves[:, len(dip) // 2].argmin()],
        ]
    )


def echo(d, a, b):
    """Stationary dust illuminated by a 91-day sinusoid. Use a thin sky-plane sheet."""
    x = clean(d["m" + a][0])
    dt = epoch(b) - epoch(a)
    valid = matched(opposed(table(d, a, b)))
    phases = np.arange(16) / 16
    # 1 arcsec at 420 pc spans 420 AU. Use both near/far-side delay variants.
    out = []
    for stretch in [0.5, 1.0, 2.0]:
        t = stretch * 420 * R * 499.005 / 86400
        for phase in phases:
            f = lambda day: bandpass(
                x * (1 + 0.09 * np.sin(2 * np.pi * (phase + (day - t) / 91.0)))
            )
            out.append(compare(f(0), f(365.25 * dt), valid, dt))
    return np.array(out)


def distortions(stars, p):
    """Project the empirical single-star residual budget onto the sampled rays.
    Also remove the differential affine field inferred from the left-out stars.
    """
    pos = stars[["x", "y"]].to_numpy()
    res = stars[["east", "north"]].values - stars[["u", "v"]].values
    x = p[p.valid & p.low.isin(MATCH)].copy()
    theta = np.deg2rad(x.pa)
    ray = np.c_[np.sin(theta), np.cos(theta)]
    xy = ray * (x.low.to_numpy()[:, None] + 2)
    mom = (ray @ res.T) ** 2
    rms = np.sqrt(np.mean([mom[x.low == lo].mean() for lo in MATCH]))
    mov = []
    for skip in range(-1, len(res)):
        use = np.arange(len(res)) != skip
        # The fitted translation cancels in an opposite pair.
        shear = np.linalg.lstsq(
            np.c_[np.ones(len(pos)), pos][use], res[use], rcond=None
        )[0][1:]
        bias = (ray * (xy @ shear)).sum(axis=1)
        mov.append(metric(x.assign(speed=bias), MATCH))
    return np.r_[
        rms,
        np.sqrt(np.mean(np.sum(res**2, axis=1))),
        np.linalg.svd(res, compute_uv=False)[0] / np.sqrt(len(res)),
    ], np.asarray(mov)


def systematics(d, i, star):
    a, b = KEYS[i]
    dt = epoch(b) - epoch(a)
    tab = table(d, a, b)
    p = opposed(tab)
    pair = matched(p)
    assert list(bands(p)) == MATCH
    geo = summary(
        d["geometry"][:, i, 18:54].reshape(-1, 2, 18),
        d["valid"][:, i, 18:54].reshape(-1, 2, 18),
    )
    np.testing.assert_allclose(d["geometry"][0, i], p.speed, atol=5e-4)
    assert np.array_equal(d["valid"][0, i], p.valid)
    est = geo[0].copy()
    np.testing.assert_allclose(est[:4], metric(p, MATCH), atol=1e-4)
    sep, same = analyzer_tests(d, a, b)
    sim = synth(d, a, b)
    trials = sim[1:]
    ref = np.array([0, 5.28, 10.53])[:, None] * np.array([1, 1, 0, 1, 0])
    assert np.max(abs(sim[0, :3] - ref)) < 0.03
    rms = np.sqrt(np.mean((trials[:, :3] - ref) ** 2, axis=0)).max(axis=0)
    err = jack(p, np.asarray(MATCH))
    delta = np.diff(p.speed.values[18:54].reshape(2, 18), axis=0)[0]
    use = pair.all(axis=0)
    az = PA[:18]
    ge = max(
        np.sqrt(5)
        * np.std(
            [np.median(delta[use & (((az + r) % 180 // 30) != j)]) for j in range(6)]
        )
        for r in [0, 10, 20]
    )
    tracks = []
    for kw in [dict(s=0.045, broad=0.24), dict(s=0.09, broad=0.50)]:
        q = opposed(table(d, a, b, **kw))
        tracks.append(summary(q.speed.values[18:54].reshape(2, 18), matched(q)))
    uncut = summary(p.speed.values[18:54].reshape(2, 18), np.ones((2, 18), bool))
    scale = np.array([logtest(d, a, b, l) for l in MATCH])
    ratio = scale[:, 4].mean()
    worst = lambda x: np.max(abs(x), axis=0)
    floors = dict(
        stars=np.full(5, star[2] / dt),
        jack=np.r_[np.nanmax(err, axis=0), ge],
        center=worst(geo - est),
        width=worst(np.array(tracks) - est),
        analyzer=worst(sep - est),
        same=worst(same),
        simulated=rms,
        light=worst(echo(d, a, b)),
        logshift=np.r_[
            0, 0, 0, abs(ratio - est[3]), abs(np.diff(scale[:, 4])[0] - est[4])
        ],
    )
    stars = pd.read_csv(ROOT / "stars.csv", dtype={"source_id": str})
    residuals, shear = distortions(stars[stars.pair == a + "-" + b], p)
    rms_rad = max(residuals[0], residuals[1] / np.sqrt(2))
    floors["star_rms"] = (
        np.array([residuals[2], residuals[2], residuals[1], rms_rad, residuals[1]]) / dt
    )
    floor = np.max(list(floors.values()), axis=0)
    print(
        "Projected, 2D and worst-direction RMS (mas)",
        residuals.round(3),
        "spurious affine shift and LOO range",
        np.round([shear[0, 3], shear[:, 3].min(), shear[:, 3].max()], 3),
    )
    print(
        a + "-" + b, "beam, waist, waist minus beam, common, matched outer minus inner"
    )
    print(
        "estimate",
        est.round(4),
        "working scales",
        floor.round(4),
        "undefined deletions by partition",
        np.isnan(err[:, 2]).sum(),
    )
    print("floors", {k: v.round(3).tolist() for k, v in floors.items()})
    print(
        "angular coverage",
        pair.sum(axis=1),
        use.sum(),
        "all pairs uncensored",
        uncut.round(3),
        "dipole plus assumed motion",
        (trans(p) + PM).round(3),
    )
    print(
        "Fast gradient >=4",
        int(np.sum(trials[:, 3, 2] >= 4)),
        "of",
        len(trials),
        "uniform false crossings",
        np.sum(trials[:, :3, 2] >= 4, axis=0),
    )
    print(
        "injected common medians",
        np.median(trials[:, :3, 3], axis=0).round(3),
        "largest static",
        trials[:, 0, 3].max().round(3),
        "stretch difference",
        np.percentile(trials[:, 4, 4], [16, 50, 84]).round(2),
        "as low as observed",
        sum(trials[:, 4, 4] <= est[4]),
    )
    print(
        "Matched bands log-ratio minimum [mas, east, north, rate, fixed mas]",
        scale[:, 1:].round(2),
    )
    print(
        "separate polarizer common",
        sep[:, 3].round(3),
        "common controls",
        same[:, 3].round(3),
    )
    assert (trials[:, :3, 2] >= 4).sum() == 0
    assert (trials[:, 3, 2] >= 4).sum() == [63, 52][i]
    assert worst(same)[3] * dt < 5.6
    assert np.allclose(scale[:, 1], [[84, 84], [56, 54]][i])
    assert (trials[:, 0, 3] >= est[3]).sum() == 0
    return est, floor, tab, p
