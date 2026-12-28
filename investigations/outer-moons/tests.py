"""Phase, coverage and empirical calibration on external sky trajectories."""

import numpy as np

from motion import (
    ORB,
    beta,
    calibrate,
    estimate,
    group,
    load,
    refine,
    residual,
    setup,
    signal,
)

CONTROLS = [28978, 20000, 55565, 307261, 145452, 202421, 84922, 55636, 26375]
SCENARIOS = {174567: (0.11, 0.16), 120347: (0.044, 0.10), 90482: (0.16,)}


def split(a):
    block = group(a["jd"])
    return block < (block[-1] + 1) * 2 // 3


def compare(D, x, y, light):
    B, rms, e = estimate(D, x, y, light)
    null = residual(D, y)
    still = residual(D, y - signal(x, 0, light, 55))
    return np.array([B, rms, null @ null - e @ e, still @ still - e @ e])


def reserved(a, n, phase):
    D, x, y = setup(a, n, phase)
    u = split(a)
    light = beta(n)
    B, rms, _ = estimate(D[u], x[u], y[u], light)
    if (~u).sum() < 7:
        return B, rms, np.nan, np.nan, np.nan
    r = residual(D[~u], y[~u])
    pred = residual(D[~u], signal(x[~u], B, light, 55))
    err = r - pred
    return B, rms, r @ r - err @ err, np.linalg.norm(pred), r @ pred / (pred @ pred)


def shift_null(a, n, phase, draws=8192):
    """One random phase per date group. Refit only B and orbit nuisance."""
    D, x, y = setup(a, n, phase)
    rng = np.random.default_rng(n)
    block = group(a["jd"])
    # Exact projected orbit on a dense phase grid, including eccentricity.
    table = np.array([setup(a, n, phase + angle)[1] for angle in np.arange(360)])
    z = table[
        rng.integers(0, 360, (draws, block[-1] + 1))[:, block], np.arange(len(x))
    ].T
    z = np.c_[x, z]
    b = y[:, None] - signal(z, 0, beta(n), 55)
    u = residual(D, z)
    v = residual(D, b)
    B = -np.sum(u * v, 0) / np.sum(u * u, 0)
    rss = np.sum((v + u * B) ** 2, 0)
    return int(np.sum(rss[1:] <= rss[0])), rss[0]


def mock(d, n, rng, runs):
    # Alternative response: a point-template Gaussian matched filter.
    # Compute blended centroid by solving the peak equation for two sources.
    amp, period = {
        174567: (143, ORB[174567][1]),
        120347: (180, ORB[120347][1]),
        90482: (250, ORB[90482][1]),
    }[n]
    D, _, y = setup(d, n, 0)
    t = d["jd"][:, None]
    ph = rng.uniform(0, 2 * np.pi, size=runs) + 2 * np.pi * (t - t.min()) / period
    theta = np.deg2rad(d["position_angle_scan"])[:, None] + rng.uniform(
        0, np.pi, size=runs
    )
    minor = rng.uniform(0.5, 1, runs)
    x = amp * (np.cos(ph) * np.cos(theta) + minor * np.sin(ph) * np.sin(theta))
    b = beta(n)
    ratio = b / (1 - b) * rng.uniform(0.85, 1.15, runs)
    width = rng.uniform(42, 75, size=runs)
    # Odd columns: offset of the fitted peak. Even: long-wing response.
    offset = np.zeros_like(x)
    for _ in range(20):
        ratio_at_peak = ratio * np.exp((2 * offset * x - x**2) / (2 * width**2))
        offset = x * ratio_at_peak / (1 + ratio_at_peak)
    offset[:, ::2] = (b * x / (1 + (x / width) ** 2) ** 1.35)[:, ::2]
    block = group(d["jd"])
    error = y[:, None] * rng.choice([-1, 1], size=(block[-1] + 1, runs))[block]
    q0 = error + offset
    u = residual(D, x)
    v = residual(D, q0 - signal(x, 0, b, 55))
    delta = -np.sum(u * v, 0) / np.sum(u * u, 0)
    # Nothing injected, nuisance fit vs. template with one free B.
    z = residual(D, error)
    h = residual(D, error - signal(x, 0, b, 55))
    B = -np.sum(u * h, 0) / np.sum(u * u, 0)
    scatter = np.sqrt(np.mean(z**2, 0))
    gain = np.sum(z**2 - (h + u * B) ** 2, 0) / scatter**2
    return delta, gain


def injection(path="scans.csv", runs=128):
    rng = np.random.default_rng(87217)
    data = [load(num, path) for num in CONTROLS]
    print(
        "controls",
        [
            (n, len(d), len(set(group(d["jd"]))))
            for n, d in zip(CONTROLS, data, strict=True)
        ],
    )
    for n, cases in SCENARIOS.items():
        out = [mock(d, n, rng, runs) for d in data if len(d) >= 12]
        delta, gain = np.concatenate(out, axis=1)
        print(
            n,
            "trials, B error 5/50/95 and 99% null gain",
            len(delta),
            np.percentile(delta, [5, 50, 95]),
            np.percentile(gain, 99),
        )
        for q in cases:
            B = q / (1 + q)
            print(
                "input q / fraction within .025 B and positive",
                q,
                np.mean(abs(delta) < 0.025),
                np.mean(delta + B > 0),
            )


def bench(path):
    n = 90482
    table = np.loadtxt("relative.csv", delimiter=",", skiprows=1)
    phase, rss = refine(table, n)
    a = load(n, path)
    D, x, y = setup(a, n, phase)
    print("Orcus HST phase offset and chi2", phase, rss)
    print("N and blocks", len(a), len(set(group(a["jd"]))), "early", sum(split(a)))
    print("calibrate", calibrate(D, x, y, beta(n)))
    print("fixed", compare(D, x, y, beta(n)))
    print("holdout", reserved(a, n, phase))
    print("null", shift_null(a, n, phase))
    print("archive-only")
    v = a["kept"] >= 3
    print(v.sum(), estimate(D[v], x[v], a["accepted"][v], beta(n))[:2])
    return phase
