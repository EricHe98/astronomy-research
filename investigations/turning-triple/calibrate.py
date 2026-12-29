"""Clock recovery and calibration before opening sector 91."""

from motion import fit, velocity, scans, A15, T0, inner_period, search, centers, np
from eclipses import timings, etv, residuals, H, REF
from occult import occultation, arrival


def mock(v, d, a, p, rng):
    # Instrument and time-series groups are kept together within a day.
    def jitter(t):
        group = np.r_[0, np.cumsum(np.diff(t) > 1)]
        return rng.standard_normal(group[-1] + 1)[group]

    y = v.copy()
    y[:, 1] = (
        velocity(y[:, 0], p) + 3 * jitter(y[:, 0]) + rng.normal(size=len(y)) * y[:, 2]
    )
    b = d.copy()
    r, _ = scans(d, p, 0.08)
    b[:, 3] += (
        r * np.hypot(b[:, 4], 0.08)
        + 0.08 * jitter(b[:, 0])
        + rng.normal(size=len(b)) * b[:, 4]
    )
    c = a.copy()
    c[:, 1] = (
        velocity(c[:, 0], p)
        + p[7]
        - p[6]
        + 1.8 * jitter(c[:, 0])
        + rng.normal(size=len(c)) * c[:, 2]
    )
    return y, b, c


def sims(rv, sky, n=256):
    rng = np.random.default_rng(54014)
    alt = fit(rv, sky)
    null = fit(rv, sky, rate=0.0)
    for j, (_, p, _) in enumerate([null, alt]):
        scores = []
        for _ in range(n):
            y, b, c = mock(rv, sky, A15, p, rng)
            z = fit(y, b, 0, data15=c)
            r = fit(y, b, data15=c)
            scores.append([z[0] - r[0], r[1][3]])
        s = np.array(scores)
        if n == 256:
            assert np.sum(s[:, 0] >= 9) == (4, 244)[j]
            if j == 0:
                assert s[:, 0].max() < null[0] - alt[0]
        print(
            ("static", "turn")[j],
            len(s),
            "gain >=9, >=obs",
            sum(s[:, 0] >= 9),
            sum(s[:, 0] >= null[0] - alt[0]),
            "rate",
            np.percentile(s[:, 1], [2.5, 50, 97.5]),
        )


def clock(d, p):
    a = timings(d)
    cc = centers(p, 2060, 2140)
    mask = np.min(abs(a[:, 1, None] - cc[:, 0]), 1) < 0.84
    m, r, z, b = residuals(a, p, mask)
    print("inner", len(a), m.sum(), np.std(r[m]) * 1440, np.std((r + z)[m]) * 1440)

    def ref(t):
        return arrival(t, REF) + etv(t, p) + np.polyval(b[::-1], t - a[:, 1].mean())

    for t, z, v in cc[::2]:
        for rev in [0, H]:
            u, w, beta, model = occultation(
                d, t, ref(t) + rev, impact=0.01257 * -z, speed=0.15
            )
            print(
                "K2 secondary",
                round(t, 5),
                round(v, 5),
                u.round(6),
                round(w * 1e3, 3),
                beta[-1].round(4),
            )


def forecast(p, cov, draws=512):
    rng = np.random.default_rng(3248)
    q = rng.multivariate_normal(p, cov, draws)
    c = centers(p, 5940, 5977)
    print("forecast", c)
    for t, z, v in c:
        out = []
        for x in q:
            tab = centers(x, t - 8, t + 8)
            if len(tab):
                row = tab[np.argmin(abs(tab[:, 0] - t))]
                if np.sign(row[1]) == np.sign(z):
                    out.append(row[[0, 2]])
        print(len(out), np.percentile(out, [2.5, 16, 50, 84, 97.5], axis=0).round(5))


def implants(k, n=22):
    from occult import loss, binphot
    from eclipses import profile

    rng = np.random.default_rng(625)
    a = timings(k)
    result = []
    # Sample entire real spotted baselines. Remove a generic equal-disk
    # profile from ordinary eclipses and keep their imperfect residuals.
    t, y = binphot(k).T
    y = y.copy()
    for _, c, u, dep, _, _ in a:
        if np.isfinite(u) and 0.015 < dep < 0.04:
            q = abs(t - c - u) < 0.12
            y[q] += dep * profile(t[q] - c - u)
    for base in [
        2063,
        2066,
        2072,
        2075,
        2078,
        2081,
        2084,
        2087,
        2093,
        2096,
        2099,
        2101,
        2106,
        2109,
        2112,
        2115,
        2118,
        2121,
        2127,
        2130,
        2133,
        2135,
    ][:n]:
        keep = abs(t - base) < 0.94
        if keep.sum() < 380:
            continue
        x = t[keep]
        ref = base + rng.uniform(-H, H)
        dt = rng.uniform(-0.08, 0.08)
        for speed, b in [(0.152, 0.015), (0.228, 0.010)]:
            f = loss(
                x,
                base + dt,
                speed,
                b,
                ref,
                q=0.995,
                ld=rng.uniform(0.50, 0.85),
                size=rng.uniform(0.985, 1.015),
                node=rng.uniform(-2, 1),
                ratio=1.0,
            )
            d = np.c_[x, y[keep] - f * rng.uniform(0.052, 0.072)]
            guesses = [
                occultation(d, base, ref, speed=s, impact=0.012, step=0.002)
                for s in [0.15, 0.227]
            ]
            z = min(guesses, key=lambda a: a[1])[0]
            result.append([base, speed, z[0] - base - dt, z[1] - speed])
    return np.array(result)
