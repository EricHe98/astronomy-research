"""Nightly astrometry of the unresolved pair. Units mas in local east and north."""

import numpy as np, pandas as pd
from dynamics import LOW, EQUAL, vanish
from stats617 import L


def nights(raw):
    a = (
        raw.groupby(["stn", "date"])
        .agg(
            n=("jd", "size"),
            jd=("jd", "median"),
            east=("u", "median"),
            north=("v", "median"),
            dx=("dx", "median"),
            dy=("dy", "median"),
            ra=("zra", "median"),
            dec=("zdec", "median"),
            dist=("zau", "median"),
        )
        .reset_index()
    )
    a["seg"] = a.groupby("stn").jd.transform(lambda x: (x.diff() > 90).cumsum())
    a["length"] = a.groupby(["stn", "seg"]).jd.transform("size")
    return a


def removed(g, k):
    t = g.jd.to_numpy()
    D = np.vander((t - t.mean()) / 365.25, N=k + 1)
    val = g[["east", "north", "dx", "dy"]].values
    r = vanish(D, val)
    return r[:, :2], r[:, 2:]


def grouped(a, k=1, keep=5):
    for s, t in a[a.length >= keep].groupby("stn"):
        q = []
        for seg, g in t.groupby("seg"):
            x, y = removed(g, k)
            q.append((seg, g, x, y))
        yield s, t, q


def mad(q):
    return 1.4826 * np.median(abs(q - np.median(q)))


def comb(a, k=1, keep=5, weight="mad", show=True):
    out = []
    for s, t, q in grouped(a, k, keep):
        x = np.concatenate([x for i, g, x, y in q]).ravel()
        y = np.concatenate([y for i, g, x, y in q]).ravel()
        dof = len(x) - 2 * (k + 1) * len(q)
        sc = mad(y) * np.sqrt(len(x) / dof)
        rms = np.sqrt(y @ y / dof)
        sigma = max(20.0, dict(mad=sc, rms=rms, flat=100.0)[weight])
        if show:
            print(
                s,
                len(t),
                len(q),
                round(sc, 1),
                round(rms, 1),
                round(abs(y).max()),
                "slope",
                np.round([x @ y / (x @ x), sigma / np.linalg.norm(x)], 4),
            )
        for i, g, x, y in q:
            out.append(
                [
                    s,
                    i,
                    g.jd.mean(),
                    len(g),
                    sigma,
                    (x * y).sum() / sigma**2,
                    (x * x).sum() / sigma**2,
                    (y * y).sum() / sigma**2,
                ]
            )
    return pd.DataFrame(
        out, columns=["stn", "seg", "jd", "n", "sigma", "yx", "xx", "yy"]
    )


def estimate(tab, detail=False):
    x = tab.xx.sum()
    y = tab.yx.sum()
    c = y / x
    within = 1 / np.sqrt(x)
    low = L - LOW
    eq = L - EQUAL
    gain = x * ((low - c) ** 2 - (eq - c) ** 2)
    time = (tab.jd - 2457300) // 365.25
    stamps = [time, tab.stn, np.arange(len(tab))]
    a = []
    for key in stamps:
        q = tab.groupby(key)[["yx", "xx"]].sum()
        d = (y - q.yx) / (x - q.xx)
        a.extend([np.std(d) * np.sqrt(len(d) - 1), d.min(), d.max()])
    if detail:
        q = tab.groupby(time)[["n", "yx", "xx"]].sum()
        print(q.assign(scale=q.yx / q.xx, err=1 / np.sqrt(q.xx)).round(4))
    return np.r_[c, within, gain, a]


def run(a):
    print(len(a), a.n.sum(), sum(a.length >= 5), a.n[a.length >= 5].sum())
    for j, w in [(1, "mad"), (0, "mad"), (1, "flat"), (1, "rms"), (2, "mad")]:
        first = j == 1 and w == "mad"
        t = comb(a, k=j, weight=w, show=first)
        print(j, w, estimate(t, first).round(4), flush=True)


def restrict(a, test):
    b = a.loc[test].copy()
    b["length"] = b.groupby(["stn", "seg"]).jd.transform("size")
    return b


def rmsfits(a, show=False):
    return estimate(comb(a, weight="rms", show=show))


def explore(a):
    for title, mask in [
        ("pre 2022", a.jd < 2459580.5),
        ("2022+", a.jd >= 2459580.5),
        ("2023 Jun+", a.jd >= 2460096.5),
        ("exclude ATLAS", ~a.stn.isin(["T05", "T08", "M22", "R17", "W68"])),
        ("ATLAS", a.stn.isin(["T05", "T08", "M22", "R17", "W68"])),
        ("3 exposures", a.n >= 3),
        ("outside mutual events", np.hypot(a.east, a.north) > 60),
        ("wide projected", np.hypot(a.east, a.north) > 150),
        ("omit early D29", (a.stn != "D29") | (a.jd > 2456800)),
    ]:
        u = restrict(a, mask)
        q = comb(u, weight="rms", show=False)
        print(title, q.n.sum(), estimate(q).round(4))


def coordinates(a, k=1, weight="rms"):
    t = comb(a, k=k, weight=weight, show=False)
    parts = []
    for s, u, q in grouped(a, k):
        sc = t.loc[t.stn == s, "sigma"].iloc[0]
        for seg, g, x, y in q:
            parts.append((g, sc, x, y))
    return parts


def pairtest(a, show=True):
    parts = coordinates(a)
    t = pd.concat([g for g, s, x, y in parts])
    x = np.vstack([x / s for g, s, x, y in parts])
    y = np.vstack([y / s for g, s, x, y in parts])
    for name, z in [("E", 0), ("N", 1), ("Both", [0, 1])]:
        u = x[:, z].ravel()
        v = y[:, z].ravel()
        print(
            name,
            "slope, error",
            round((u @ v) / (u @ u), 5),
            round(1 / np.linalg.norm(u), 5),
            "costs",
            [
                round(float(np.sum((v - h * u) ** 2)), 2)
                for h in (0, 0.004491, L - EQUAL, L - LOW)
            ],
        )
    # Allow errors in l to be an arbitrary function of time, filter and geometry,
    # independently bounded on each night. Residual maker is symmetric.
    x0 = np.vstack([g[["east", "north"]].values / s for g, s, x, y in parts])
    kernel = (x * x0).sum(1) / (x * x).sum()
    val = (x * y).sum() / (x * x).sum()
    assert abs(kernel.sum() - 1) < 1e-7
    print("worst coherent light bias multiplier", abs(kernel).sum())
    print("required effective light at low mass", val + LOW)
    print(
        "maximum absolute nightly photocentre displacement bias per 1 mas",
        np.sum([np.linalg.norm(i, axis=1).sum() / s**2 for g, s, i, j in parts])
        / (x * x).sum(),
    )
    return kernel


def flips(a, N=32768):
    # Night residuals projected and then flipped by common observing season across sites.
    # Stress noise floor with per-survey flips and use weaker of two designs.
    t = comb(a, weight="rms", show=False)
    c = t.yx.sum() / t.xx.sum()
    rng = np.random.default_rng(61298)
    for name, key in [
        ("season", (t.jd - 2457300) // 365.25),
        ("site", t.stn),
        ("network", t.stn.replace(["R17", "T05", "T08", "W68", "M22"], "ATLAS")),
    ]:
        block = t.groupby(key)[["xx", "yx"]].sum()
        z = (block.yx - c * block.xx).values / t.xx.sum()
        # Common sign per whole block preserves its leverage and internal correlations.
        exact = len(z) <= 16
        flags = (
            ((np.arange(2 ** len(z))[:, None] >> np.arange(len(z))) % 2) * 2 - 1
            if exact
            else rng.choice([-1, 1], (N, len(z)))
        )
        err = flags @ z
        # Error bounds here are finite-sample stress tests, not calibrated tail probabilities.
        print(
            name,
            len(block),
            "centred flips",
            len(err),
            "max slope error",
            abs(err).max(),
            "min prediction if light=.40, low mass",
            0.40 - LOW + err.min(),
        )


def rotate(a):
    from dynamics import grundy

    xy = grundy(*[a[name].values for name in ["jd", "ra", "dec", "dist"]])
    alt = a.copy()
    alt[["east", "north"]] = xy[:, :, 0]
    print(
        "Grundy vector difference quantiles (mas)",
        np.percentile(
            np.linalg.norm(a[["east", "north"]].values - xy[:, :, 0], axis=1),
            [10, 50, 90],
        ),
    )
    print("Grundy slopes", rmsfits(alt).round(4))
    A = np.zeros((2, 2))
    b = np.zeros(2)
    for g, sc, x, y in coordinates(a):
        t = g.jd.values
        pred = (
            vanish(
                np.c_[np.ones(len(t)), t - t.mean()], xy[g.index].reshape(len(g), -1)
            ).reshape(-1, 2)
            / sc
        )
        A += pred.T @ pred
        b += pred.T @ y.ravel() / sc
    v = np.linalg.solve(A, b)
    phi = np.deg2rad(np.arange(3600) / 10)
    circ = np.c_[np.cos(phi), np.sin(phi)]

    def cost(c):
        return np.sum((c @ A) * c, axis=-1) - 2 * c @ b

    print("Grundy free quadratures", v, "cost from zero", cost(v))
    for l in [L, 0.40]:
        u = cost((l - LOW) * circ)
        print(
            l,
            "best low-mass cost above zero, free rotation",
            u.min(),
            np.argmin(u) / 10,
        )


def slow(a, state, t0):
    from dynamics import propagate, sky

    q = a[a.length >= 5].copy()
    d = q.dist.values
    jd = q.jd.values
    _, phi = propagate(state, jd - 2455197.5 - t0 - d * 0.00577551833)
    D = (sky(q.ra.values, q.dec.values) @ phi) / d[:, None, None]
    D[:, :, 3:] /= 365.25
    s = pd.get_dummies(q.stn, dtype=float).values
    H = np.kron(s, np.eye(2))
    k = comb(a, weight="rms", show=False)
    w = 1 / q.stn.map(k.groupby("stn").sigma.first()).values.repeat(2)
    for name, G in [
        ("orbit + site", H),
        (
            "orbit + site/drift",
            np.c_[H, H * (jd - jd.mean()).repeat(2)[:, None] / 365.25],
        ),
    ]:
        B = np.c_[D.reshape(-1, 6), G]
        x, y = vanish(
            B * w[:, None],
            np.stack(
                [q[["east", "north"]].values.ravel(), q[["dx", "dy"]].values.ravel()],
                axis=1,
            )
            * w[:, None],
        ).T
        print(
            name,
            "slope, RMS, reference difference",
            x @ y / (x @ x),
            np.sqrt(np.mean(y * y)),
            np.sum((y - (L - LOW) * x) ** 2 - (y - (L - EQUAL) * x) ** 2),
        )


def simultaneous(a, z, ctrl, N=16384):
    """Retrospective joint test at the actual cadence, conservative 0.021 ground floor.
    Bootstrap whole ground years across surveys. Re-use the same annual multiplicity in
    the numerator and denominator. Add simulated flux changes shared across instruments.
    """
    from stats617 import groups, response, vanish, tangent

    rng = np.random.default_rng(6170617)
    tab = comb(a, weight="rms", show=False)
    yr = tab.groupby((tab.jd - 2457300) // 365.25)[["xx", "yx"]].sum()
    j = rng.integers(0, len(yr), (N, len(yr)))
    e = yr.yx.values[j].sum(1) / yr.xx.values[j].sum(1) - yr.yx.sum() / yr.xx.sum()
    e *= max(1.0, 0.021 / np.std(e))
    # One experimental exposure of a control block may be repeated for a longer block.
    g = groups(z.jd.values)
    blocks = [
        np.resize(k.res.values, 4)
        for _, p in ctrl.groupby("mp")
        for _, k in p.groupby(groups(p.jd.values))
    ]
    b = rng.integers(0, len(blocks), (N, g.max() + 1))
    y = np.array(blocks)[b[:, g], [sum(g[:i] == j) for i, j in enumerate(g)]]
    y += rng.normal(0, 1.5, b.shape)[:, g]
    x = z.x.values
    v = vanish(tangent(z), x)
    shared = rng.uniform(0.40, 0.49, (N, 1))
    light = np.clip(shared + rng.normal(0, 0.019, b.shape)[:, g], 0.36, 0.54)

    def gain(slope, sigma):
        return ((slope - (L - LOW)) ** 2 - (slope - (L - EQUAL)) ** 2) / sigma**2

    print(
        "Joint simulation",
        N,
        "per reference. Annual resample quantiles",
        np.quantile(e, [0.005, 0.5, 0.995]),
    )
    wrong = []
    for w in (np.inf, 90.0, 55.0, 45.0):
        gaia = (y + response(x, light, w) * x) @ v / (v @ v)
        for truth, sg in ((LOW, -1), (EQUAL, 1)):
            # same noisy pairs, test both possible truths
            ga = gain(gaia - truth, 0.016) * sg
            gr = gain(shared[:, 0] + e - truth, 0.021) * sg
            good = (ga >= 9) & (gr >= 4)
            bad = (ga <= -9) & (gr <= -4)
            print(
                w,
                round(truth, 5),
                "both correct, undecided, both wrong, ground alone wrong",
                good.sum(),
                N - good.sum() - bad.sum(),
                bad.sum(),
                sum(gr <= -4),
            )
            wrong.append(np.mean(bad))
    return max(wrong)


def cadence(raw, a):
    # Verify sensitivity to night boundaries and third-party catalogues.
    for name, q in [
        (
            "short only",
            raw[
                raw.groupby(["stn", "date"]).jd.transform("max")
                - raw.groupby(["stn", "date"]).jd.transform("min")
                < 0.125
            ],
        ),
        ("Gaia reference stars", raw[raw.astcat.str.startswith("Gaia")]),
        ("older grids", raw[~raw.astcat.str.startswith("Gaia")]),
    ]:
        t = comb(nights(q), weight="rms", show=False)
        print(name, t.n.sum(), estimate(t).round(4))
    # Refit nightly means across both coordinates instead of robust centres.
    b = a.copy()
    b[["east", "north", "dx", "dy"]] = (
        raw.groupby(["stn", "date"])[["u", "v", "dx", "dy"]].mean().values
    )
    print("Nightly means", rmsfits(b).round(4))
    # Compare a 0.8 arcsec Gaussian peak against a flux centroid at the actual separations.
    from stats617 import response

    b = a.copy()
    sep = np.hypot(a.east, a.north).values
    for seeing in [0.8, 1.5]:
        f = response(sep, L, seeing * 1000 / 2.355)
        b[["dx", "dy"]] = (
            a[["dx", "dy"]].values + (L - f[:, None]) * a[["east", "north"]].values
        )
        print("Peak correction", seeing, rmsfits(b).round(5))


def pairs(a):
    # Pair adjacent site nights without replacement, 1/2 to 3 days apart.
    # Difference directly, without using the 90-day segments or a solar-orbit fit.
    t = comb(a, weight="rms", show=False)
    b = []
    for s, g in a.groupby("stn"):
        sigma = t.loc[t.stn == s, "sigma"].iloc[0]
        i = 0
        while i + 1 < len(g):
            r, q = g.iloc[i : i + 2].itertuples()
            if 0.5 <= q.jd - r.jd <= 3:
                u = np.array([q.east - r.east, q.north - r.north])
                v = np.array([q.dx - r.dx, q.dy - r.dy])
                b.append(
                    [
                        s,
                        i,
                        r.jd,
                        1,
                        sigma,
                        (u @ v) / (2 * sigma**2),
                        (u @ u) / (2 * sigma**2),
                        (v @ v) / (2 * sigma**2),
                    ]
                )
                i += 2
            else:
                i += 1
    tab = pd.DataFrame(b, columns=t.columns)
    print("Adjacent pairs", len(tab), tab.stn.nunique(), estimate(tab).round(5))
    return estimate(tab)


def adversary(raw, a):
    """Use means, so each single-exposure displacement has an exact linear influence.
    Hold the observed per-site scales fixed. Bound shifts in the two centres of light
    separately by the same maximum radius, allowing alignment with the score each time.
    """
    from dynamics import RAD, AU

    q = a.copy()
    q[["east", "north", "dx", "dy"]] = (
        raw.groupby(["stn", "date"])[["u", "v", "dx", "dy"]].mean().values
    )
    w = []
    h = []
    for g, sc, x, y in coordinates(q):
        w.append(g[["stn", "date", "n"]].assign(u1=x[:, 0] / sc**2, v1=x[:, 1] / sc**2))
        h.append((x * x).sum() / sc**2)
    den = sum(h)
    j = raw.merge(pd.concat(w), on=["stn", "date"], validate="many_to_one")
    assert len(j) == 3925
    uv = j[["u1", "v1"]].values / (j.n.values[:, None] * den)
    leverage = (uv * j[["u", "v"]].values).sum(1)
    assert abs(leverage.sum() - 1) < 1e-8
    obs = (uv * j[["dx", "dy"]].values).sum()
    np.testing.assert_allclose(obs, rmsfits(q)[0], atol=1.0e-10)
    # Effective change of the photocentre coefficient per km of coherent displacement.
    perkm = np.sum(np.linalg.norm(uv, axis=1) * RAD / (j.zau.values * AU))
    lo = (leverage * np.where(leverage > 0, 0.40, 0.49)).sum() - LOW
    # Worst-case extension: eclipses or shadows can change the light split entirely.
    sep = np.hypot(j.u, j.v) * j.zau * AU / RAD
    for r in [130, 280, 330]:
        close = sep < r
        edge = (
            leverage
            * np.where(
                leverage > 0, np.where(close, 0.0, 0.40), np.where(close, 1.0, 0.49)
            )
        ).sum() - LOW
        print(
            "Relax light bounds inside km",
            r,
            close.sum(),
            "minimum slope, remaining km to centre",
            round(edge, 5),
            round((edge - obs) / perkm, 2),
        )
    for radius in [0, 20, 57, 66, 80]:
        print(
            "Envelope: radius km, minimum low-mass slope, difference from mean data",
            radius,
            round(lo - radius * perkm, 5),
            round(lo - radius * perkm - obs, 5),
        )
    print(
        "Mean-slope, kernel L1, per km, required km at worst allowed light",
        obs,
        abs(leverage).sum(),
        perkm,
        (lo - obs) / perkm,
    )
    # Preserve real surveys' sampling and refit weights from the changed measurements.
    for b in (LOW, EQUAL):
        for l in (0.40, L, 0.49):
            d = raw.copy()
            d[["dx", "dy"]] += (l - b - obs) * raw[["u", "v"]].values
            print(
                "Pre-aggregation insert b / light, ideal slope, recovered slope",
                round(b, 5),
                l,
                round(l - b, 5),
                round(rmsfits(nights(d))[0], 5),
            )
    return (lo - obs) / perkm
