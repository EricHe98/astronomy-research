"""Timing in barycentric dynamical days. Fluxes in ppm of a common SAP level."""

import numpy as np

DAY = 86400.0
PORB = 0.411655610
ORB0 = 45171.7784
SPIN0 = 45171.500042
P = 0.00038283263840
PDOT = 5.642e-14
PDD = 3.43e-19
LIGHT = 2.04


def orbit(t):
    return (t - ORB0) / PORB


def timing(t, delay=LIGHT, cubic=True):
    # Two iterations suffice to invert t = T0 + P E + P Pdot E^2/2 + P^2 Pddot E^3/6.
    u = (t - SPIN0) - delay * np.cos(2 * np.pi * orbit(t)) / DAY
    v = u.copy()
    for _ in range(2):
        v = u - 0.5 * PDOT / P * v**2 - (PDD if cubic else 0) / (6 * P) * v**3
    return v / P


def select(t):
    block = np.floor((t - t[0]) * DAY / 300 + 0.01).astype(int)
    return np.bincount(block)[block] >= 12, block


def center(t, block, y):
    # Local linear projection including irregular timing. Use on both sides of every regression.
    w = np.bincount(block).clip(1)
    mean = lambda z: np.bincount(block, z) / w
    u = (t - mean(t)[block]) * DAY
    z = mean(u * u).clip(1e-7)

    def residual(v):
        s = v - mean(v)[block]
        return s - u * (mean(s * u) / z)[block]

    if y.ndim == 1:
        return residual(y)
    return np.column_stack([residual(c) for c in y.T])


def search(d):
    from astropy.timeseries import LombScargle

    keep, groups = select(d["t"])
    t = d["t"][keep]
    y = d["y"][keep].astype(float)
    r = center(t, groups[keep], y / np.median(y))
    t = (t - t[0]) * DAY
    a, b = 1 / 160, 1 / 45
    h = 1 / (6 * t[-1])
    freq, psd = LombScargle(t, r).autopower(
        minimum_frequency=a,
        maximum_frequency=b,
        samples_per_peak=6,
        method="fast",
        normalization="psd",
    )
    best = np.argsort(psd)[::-1]
    chosen = []
    for i in best:
        if all(abs(freq[i] - freq[j]) > 10 * h for j in chosen):
            chosen.append(i)
        if len(chosen) == 6:
            break
    return (
        [
            (1 / freq[i], 2000 * np.sqrt(psd[i] / len(t)), psd[i] / np.median(psd))
            for i in chosen
        ],
        len(t),
        t[-1],
    )


def harmonics(phi):
    a = 2 * np.pi * (phi % 1)
    return np.column_stack([np.cos(a), np.sin(a), np.cos(2 * a), np.sin(2 * a)])


def transfer():
    # Ten 1.98 s live integrations, centered at 2 s spacing. The second response is negative.
    f = np.arange(1, 3) / (P * DAY)
    return np.sinc(f * 1.98) * np.cos(
        2 * np.pi * f[:, None] * np.arange(-9, 10, 2)
    ).mean(axis=1)


def frame(d, base=None):
    keep, b = select(d["t"])
    m = {k: v[keep].astype(float) for k, v in d.items()}
    t = m["t"]
    b = m["bin"] = np.unique(b[keep], return_inverse=True)[1]
    base = float(np.median(m["y"])) if base is None else base
    means = lambda z: np.bincount(b, z) / np.bincount(b)
    tb = m["tb"] = means(t)
    fb = m["fb"] = 1e6 * (means(m["y"]) / base - 1)
    m["base"] = base
    m["r"] = center(t, b, m["y"] * 1e6 / base)
    cell = (20 * (orbit(tb) % 1)).astype(int)
    bline = np.array(
        [np.percentile(fb[cell == i], 20) if i in cell else np.nan for i in range(20)]
    )
    m["ex"] = fb - bline[cell]
    m["cycle"] = np.unique(np.floor(orbit(tb)), return_inverse=True)[1]
    return m


def design(m, clock="cubic", delay=LIGHT):
    t = m["t"]
    if clock == "mirror":
        # Reflect the barycentric frequency, retaining the physical sign of the delay.
        tt = (t - t.mean()) * DAY
        f = np.polyfit(tt, m["n"] - m["n"][0], 1)[0]
        u = tt - delay * np.cos(2 * np.pi * orbit(t))
        phi = f * u - timing(t, delay)
    else:
        phi = timing(t, delay, cubic=clock != "quad")
    return center(t, m["bin"], harmonics(phi))


def stats(x, y, g):
    # Per-orbit sufficient statistics, allowing arbitrary whole-block contrasts.
    R = np.column_stack((x, y))
    return np.array([[np.bincount(g, a * b) for b in R.T] for a in R.T]).transpose(
        2, 0, 1
    )


def fit(S):
    A = S[..., :-1, :-1]
    d = S[..., :-1, -1]
    h = np.linalg.solve(A, d[..., None])[..., 0]
    return h, (d * h).sum(axis=-1)


def jack(a):
    return a.std(axis=0) * np.sqrt(len(a) - 1)


def campaign(m, clock="cubic", delay=LIGHT):
    x = design(m, clock, delay)
    g = m["cycle"][m["bin"]]
    s = stats(x, m["r"], g)
    tot = s.sum(0)
    return fit(tot), fit(tot - s), s


def amp(h):
    return np.linalg.norm(h.reshape(*h.shape[:-1], 2, 2), axis=-1)


def vectors(a):
    return a.reshape(2, 2) / amp(a)[:, None]


def projection(h, u):
    return (h.reshape(*h.shape[:-1], 2, 2) * u).sum(-1)


def train_trials(m, N=2048):
    # Each draw changes signs on whole binary cycles, keeping real bursts and sampling.
    # Independent of first-half phases: fixed cosine and sine pair as a matched template.
    x = design(m)
    w = design(m, "mirror")
    st = design(m, delay=0)
    j = m["cycle"][m["bin"]]
    rng = np.random.default_rng(991822)
    unit = np.eye(2)
    blocks = stats(np.column_stack((x, w, st)), m["r"], j)
    signed = rng.choice([-1.0, 1.0], (N, len(blocks))) @ blocks[:, :-1, -1]
    normal = blocks.sum(0)[:-1, :-1]
    result = []
    for strength in (0, 150, 300, 600, 1200):
        # Integrate an independently generated pulse over ten 2s subexposures, circular
        # orbit with small phase and amplitude errors, and linear rather than cubic local clock.
        t = m["t"]
        ph = timing(t, 2.1)
        phi = ph.mean() + (
            t
            - t.mean()
            - 2.1
            / DAY
            * (np.cos(2 * np.pi * orbit(t)) - np.cos(2 * np.pi * orbit(t)).mean())
        ) / (P + PDOT * (t.mean() - SPIN0) + 0.5 * PDD * (t.mean() - SPIN0) ** 2)
        a = 2 * np.pi * (phi % 1)
        y = (
            sum(
                np.cos(a + 2 * np.pi * h / 33.0768)
                + np.sin(2 * a + 4 * np.pi * h / 33.0768)
                for h in range(-9, 10, 2)
            )
            / 10
        )
        slope = center(t, m["bin"], y)
        add = stats(np.column_stack((x, w, st)), slope, j)[:, :-1, -1]
        r = signed + strength * add.sum(0)
        gains = []
        for i in [0, 4, 8]:
            u = r[:, i : i + 4]
            B = normal[i : i + 4, i : i + 4]
            h = np.linalg.solve(B, u.T).T
            gains.append((h * u).sum(1))
            if i == 0:
                # Use the empirical null spread below for sizing, not the final block criterion.
                obs = projection(h, unit) * np.sign(transfer())
                if strength == 0:
                    floor = obs.std(0)
                recovered = obs > 3 * floor
        result.append(
            (
                strength,
                *recovered.sum(0),
                np.sum(recovered[:, 0] & (gains[0] > gains[1]) & (gains[0] > gains[2])),
            )
        )
    return floor, result


def stategroups(m, cut=0.90, lo=0.50, clock="cubic", delay=LIGHT):
    x = design(m, clock, delay)
    g = m["cycle"][m["bin"]]
    q = m["ex"]
    bot, top = np.quantile(q, [lo, cut])
    masks = [q <= bot, q >= top]
    sets = []
    for mask in masks:
        k = mask[m["bin"]]
        u = stats(x[k], m["r"][k], g[k])
        sets.append(np.pad(u, ((0, len(np.unique(g)) - len(u)), (0, 0), (0, 0))))
    return np.stack(sets)


def nulls(s, u, seed=99166, N=8192):
    rng = np.random.default_rng(seed)
    # Under equal pulse vectors fit one common template. Flip whole-cycle scores about it.
    a = fit(s.sum(axis=(0, 1)))[0] if len(s) == 2 else np.zeros(4)
    score = s[:, :, :-1, -1] - s[:, :, :-1, :-1] @ a
    z = rng.choice([-1.0, 1.0], (N, s.shape[1]))
    draws = np.array(
        [np.linalg.solve(ss.sum(0)[:-1, :-1], (z @ rr).T).T for ss, rr in zip(s, score)]
    )
    return projection(draws[-1] - draws[0] if len(s) == 2 else draws[0], u)


def compare(train, test):
    (a0, _), (a0jk, _), _ = campaign(train)
    u = vectors(a0)
    udel = np.array([vectors(row) for row in a0jk])
    out = []
    for m in [train, test]:
        (a, gain), (aj, v), s = campaign(m)

        def err(c, j):
            block = jack(projection(j, u))
            return np.hypot(block, jack(projection(c, udel))) if m is test else block

        count = (nulls(s[None], u) >= projection(a, u)).sum(0)
        print("clock", a, projection(a, u), err(a, aj), count)
        ss = stategroups(m)
        tot = ss.sum(1)
        coef = fit(tot)[0]
        j = fit(tot[:, None] - ss)[0]
        da = coef[1] - coef[0]
        dj = j[1] - j[0]
        out.append(
            (projection(a, u), err(a, aj), count, projection(da, u), err(da, dj))
        )
        print(
            "states",
            projection(coef, u),
            "diff",
            projection(da, u),
            err(da, dj),
            "cross",
            projection(da, u[:, ::-1] * [-1, 1]),
            "rank",
            (abs(nulls(ss, u)) >= abs(projection(da, u))).sum(0),
        )
        print("state delta span", np.percentile(projection(dj, u), [0, 100], axis=0))
        for label, delay in [("mirror", LIGHT), ("cubic", 0), ("cubic", -LIGHT)]:
            (_, ref), (_, jr), _ = campaign(m, label, delay)
            print("gain vs", label, delay, gain - ref, "±", jack(v - jr))

    return np.array(out)


def add_checks(d, base):
    # Sensitivity, not a new red detection test. Background and local clocks.
    m = frame(d, base)
    (_, gain), (aj, _), s = campaign(m)
    a = fit(s.sum(0))[0]
    k = m["cycle"][m["bin"]]
    x = design(m)
    t = m["t"]
    bg = fit(stats(x, center(t, m["bin"], m["b"] * 1e6 / m["base"]), k).sum(0))[0]
    z = m["ex"][m["bin"]] * 1e-6
    cont = fit(stats(np.c_[x, x * (z - z.mean())[:, None]], m["r"], k).sum(0))[0]
    offsets = []
    for j in [*range(-24, -3), *range(4, 25)]:
        h = center(t, m["bin"], harmonics(timing(t) + j * (t - t[0]) / (t[-1] - t[0])))
        offsets.append(amp(fit(stats(h, m["r"], k).sum(0))[0]))
    print(
        "free amp / JK, SAP background in target ppm, change per 10% excess, neighboring counts",
        amp(a),
        jack(amp(aj)),
        amp(bg),
        0.1 * projection(cont[4:], vectors(a)),
        (offsets >= amp(a)).sum(0),
    )
    return amp(a)
