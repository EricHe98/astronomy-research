"""Independent checks of the frequency profiler and integration resolution."""

import json
import sys
from pathlib import Path

import numpy as np


def verify_cache():
    import pandas as pd
    from archive import P, S
    from scipy.optimize import minimize_scalar
    from smear import compare
    from timing import band
    from velocities import read

    rng = np.random.default_rng(20261225)
    diff = []
    for trial in range(20):
        n = rng.integers(3, 14)
        t = np.cumsum(rng.uniform(942, 1220, n))
        s = rng.uniform(870, 900, n)
        e = rng.uniform(18, 80, n)
        v = rng.normal(0, 320, n)
        periods = np.array([19.32, 35.0, 59.0, 61.0, 98.0, 320.0])
        a, k = band(t, s, v, e, periods)
        for j, p in enumerate(periods):
            limit = (2 * np.pi * 1.3271244e11 * 1.44 / (60 * p)) ** (1 / 3)
            yc = (v - np.average(v, weights=e**-2)) / e

            def mod(phi):
                x = np.sinc(s / (60 * p)) * np.sin(
                    2 * np.pi * (t - t[0]) / (60 * p) + np.asarray(phi)[..., None]
                )
                xc = (x - np.average(x, axis=-1, weights=e**-2)[..., None]) / e
                amp = np.clip((xc @ yc) / (xc**2).sum(-1), -limit, limit)
                return np.sum((yc - amp[..., None] * xc) ** 2, axis=-1)

            angles = np.linspace(0, np.pi, 600, endpoint=False)
            cost = mod(angles)
            b = min(
                minimize_scalar(
                    mod, bounds=[x - 0.006, x + 0.006], method="bounded", options={"xatol": 1e-12}
                ).fun
                for x in angles[(cost <= np.roll(cost, 1)) & (cost <= np.roll(cost, -1))]
            )
            diff.append(a[j] - b)
    assert len(diff) == 120 and max(abs(np.asarray(diff))) < 3.0e-5
    print(
        "Largest difference in chi-square across 120 direct phase checks",
        max(abs(np.asarray(diff))),
    )

    df = pd.read_csv(P / "broadening.csv")
    dev = []
    for _, row in df[df.smear].iterrows():
        fit = compare(read(S / row.file), row.period, True, steps=41)
        dev.append((abs(row.chi - fit["chi"]), abs(row.K - fit["K"])))
    assert np.max(dev, axis=0)[0] < 0.01
    print("Maximum changes in chi-square and K for 41 integration nodes", np.max(dev, axis=0))


def independent_fit(t, duration, velocity, error, apo, bands, nights=None, jitter=0):
    """NumPy-only search, independent of the production frequency profiler."""
    offsets = np.column_stack([apo, ~apo]).astype(float)
    y = velocity / error
    zero = offsets / error[:, None]
    whitener = None
    if nights is not None:
        if jitter:
            n = nights / error[:, None]
            whitener = np.linalg.inv(np.linalg.cholesky(np.eye(len(t)) + jitter**2 * n @ n.T))
            zero, y = whitener @ zero, whitener @ y
        else:
            zero = nights / error[:, None]
    Q = np.linalg.qr(zero)[0]
    y = y - Q @ (Q.T @ y)
    flat = y @ y

    def cost(f):
        # Integrate each sinusoid over the actual start and end of the exposure.
        angle = (2 * np.pi * f[:, None]) * t
        half = np.pi * f[:, None] * duration
        z = (np.exp(1j * (angle + half)) - np.exp(1j * (angle - half))) / (2j * half * error)
        if whitener is not None:
            z = z @ whitener.T
        z -= (z @ Q) @ Q.T
        X = np.stack([z.real, z.imag], axis=-1)
        T = np.swapaxes(X, 1, 2)
        b = np.linalg.solve(T @ X, (T @ y)[..., None])
        return np.sum((y - (X @ b)[..., 0]) ** 2, axis=1)

    best = []
    for lo, hi in bands:
        low, high = 1 / hi, 1 / lo
        f = np.linspace(low, high, int(np.ceil(16 * np.ptp(t) * (high - low))) + 1)
        step = f[1] - f[0]
        chi = np.concatenate([cost(f[i : i + 4096]) for i in range(0, len(f), 4096)])
        ix = np.flatnonzero((chi <= np.r_[np.inf, chi[:-1]]) & (chi <= np.r_[chi[1:], np.inf]))
        centers = f[ix[np.argsort(chi[ix])[:16]]]
        for _ in range(7):
            grid = np.clip(centers[:, None] + step * np.linspace(-1, 1, 21), low, high)
            values = cost(grid.ravel()).reshape(grid.shape)
            win = values.argmin(axis=1)
            centers = grid[np.arange(len(grid)), win]
            step /= 10
        score = cost(centers)
        j = score.argmin()
        best.append((1 / centers[j], score[j]))
    return flat, best


def nightly_check(t, duration, v, e, apo):
    """Can within-night changes distinguish the orbit without a stable zero point?"""
    days = np.floor(t / 1440).astype(int)
    group = (days[:, None] == np.unique(days)).astype(float)
    assert group.shape == (19, 8) and (group.sum(0) == 1).sum() == 1
    # Local windows for the neighboring cycle counts. Include both 80.85 modes.
    bands = [(18, 60), (60, 360), (62.568, 62.712), (80.8, 80.9), (91, 91.2),
             (85.659, 85.670), (85.689, 85.699)]
    _, free = independent_fit(t, duration, v, e, apo, bands, nights=group)
    _, shared = independent_fit(t, duration, v, e, apo, bands[1:], nights=group, jitter=20)
    np.testing.assert_allclose([z[1] for z in free],
                               [27.273, 4.262, 149.417, 13.798, 9.910, 9.607, 6.121], atol=.001)
    np.testing.assert_allclose([z[1] for z in shared],
                               [5.219, 189.655, 19.202, 17.529, 40.247, 80.125], atol=.001)
    _, adjacent = independent_fit(t, duration, v, e, apo, bands[-2:])
    np.testing.assert_allclose([z[1] for z in adjacent], [82.074, 180.738], atol=.001)
    spans = []
    for p, chi in (free[1], free[-1]):
        z = np.exp(2j*np.pi*t/p)*np.sinc(duration/p)
        design = np.column_stack([z.real, z.imag, group])
        b = np.linalg.lstsq(design/e[:, None], v/e, rcond=None)[0]
        np.testing.assert_allclose(np.sum(((design@b-v)/e)**2), chi, atol=1e-6)
        spans.append([np.ptp(b[2:][group[~apo].sum(0) >= k]) for k in [1, 2]])
    np.testing.assert_allclose(spans, [[33.15, 29.87], [266.48, 86.08]], atol=.02)
    cycles_per_day = 1440 * (1/free[1][0] - 1/free[-1][0])
    print("Nightly zero test, periods (min), chi-square, DESI offset spans (all, repeated nights in km/s)")
    print("Free", np.round(free, 5), np.round(spans, 2))
    print("Shared 20 km/s, 60 min and up", np.round(shared, 5))
    print("Separation in cycles at 27 h, 90 d", np.round(cycles_per_day*np.array([27/24, 90]), 4))


def verify_orbit():
    """Only NumPy and the committed record. No archive imports, cache or network."""
    record = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf8"))
    data = record["J0831"]
    obs = data["nominal_data"]
    t, s, v, e, site, exp = [
        np.array([r[key] for r in obs]) for key in ("t", "s", "v", "e", "site", "exp")
    ]
    apo = site == "APO"
    t = (t - 59276) * 1440
    assert (len(obs), apo.sum()) == (19, 6)
    for name in ["best", "rounded_paper", "best_short"]:
        z = data["fits"][name]
        a, b, ap, kitt = z["coef"]
        phase = 2 * np.pi * t / z["P"]
        half = s * np.pi / (60 * z["P"])

        def primitive(theta):
            return a * np.sin(theta) - b * np.cos(theta)

        pred = (primitive(phase + half) - primitive(phase - half)) / (2 * half) + np.where(
            apo, ap, kitt
        )
        np.testing.assert_allclose(pred, z["model"], rtol=0, atol=1.0e-6)
        assert abs(np.sum(((pred - v) / e) ** 2) - z["chi2"]) < 1.0e-6
    flat, (short, long) = independent_fit(t, s / 60, v, e, apo, [(18, 60), (60, 360)])
    np.testing.assert_allclose(
        [flat, short[1], *long], [405.51165, 80.31336, 85.679271, 6.27771], rtol=0, atol=0.00001
    )
    assert len(data["night_removals"]) == 8 and all(
        abs(n["(60, 360)"][0][0] - long[0]) < 0.001 for n in data["night_removals"].values()
    )
    assert (np.abs((v[apo] - data["DESI_to_Sloan"][0]["pred"]) / e[apo]) < 1).all()
    nightly_check(t, s / 60, v, e, apo)
    published = data["jiang_replay"]
    rows = published["velocities"]
    assert len(rows) == 7
    xv, rv, err, ids = [np.array([r[k] for r in rows]) for k in ("MJD", "RV", "e_RV", "exp")]
    theta = 2 * np.pi * (xv - xv.min()) / 0.04345
    mat = np.column_stack((np.cos(theta), np.sin(theta), np.ones(7)))
    b = np.linalg.lstsq(mat / err[:, None], rv / err, rcond=None)[0]
    assert abs(np.linalg.norm(b[:2]) - 126.947032) < 0.00001
    assert round(1 - np.var(rv - mat @ b) / np.var(rv), 4) == 0.985
    overlap = (~apo) & np.isin(exp, ids)
    assert overlap.sum() == 7 and np.array_equal(exp[overlap], ids)
    for name, mask in [("nonoverlap", ~overlap), ("published_plus_sloan", apo | overlap)]:
        vel, err2 = v.copy(), e.copy()
        vel[overlap] = rv
        err2[overlap] = np.hypot(err, 15)
        _, fits = independent_fit(
            t[mask], s[mask] / 60, vel[mask], err2[mask], apo[mask], [(60, 360), (62.568, 62.712)]
        )
        for fit, k in zip(fits, ["(60, 360)", "(62.568, 62.712)"]):
            np.testing.assert_allclose(
                fit, published[name]["peaks"][k][0][:2], atol=0.00001, rtol=0
            )
        print(name, fits)
    # The base pipeline can run before the extension has been assembled.
    if "extension" in record:
        ext = record["extension"]
        lines = ext["spectroscopy"]["high_lines"]
        for period, total in lines["profile_cost"].items():
            pooled = []
            for name, costs in lines["pooled"].items():
                summed = sum(
                    lines["lines"][site + "_" + name]["fits"][period]["cost"]
                    for site in ("APO", "KITT")
                )
                assert abs(summed - costs[period]) < 1.0e-8
                pooled.append(summed)
            assert abs(sum(pooled) - total) < 1.0e-8
        assert len(ext["observing_design"]) == 27
        for trials in ext["observing_design"].values():
            assert len(trials) == 5
            assert all(0 <= z["gap12"] <= z["preferred"] <= 1 for z in trials.values())
        assert all(isinstance(x["source_id"], str) for x in record["physical"]["neighbors"])
        assert all(len(r["science_sha256"]) == 64 for r in ext["TESS"]["sectors"].values())
        selection = ext["repeat_search"]
        assert set(selection["check"]) == set(selection["historical_review"]) | set(
            selection["corrected_review"]
        )
    print(
        "J0831 velocity integrals, profile search, deletions, forecast and Jiang comparisons passed"
    )


if __name__ == "__main__":
    if sys.argv[1:] == ["--orbit"]:
        verify_orbit()
    elif not sys.argv[1:]:
        verify_cache()
    else:
        raise SystemExit("usage: verify.py [--orbit]")
