"""Measured eclipse arrival offsets. Exploratory, after the colour test."""

import numpy as np
from scipy.optimize import minimize_scalar
from shape import P, light


def arrival(a, j, col=3, limb=None):
    a = a[a[:, 1] % 2 == j]
    s = a[0, 0]
    duration = (
        0.4904
        if s < 0
        else 0.5 if s < 20 else 1 / 6 if s < 74 else 1 / 18 if s < 100 else 1 / 30
    )
    f = a[:, col]
    if limb is None:
        limb = 0.365 if s < 0 else 0.25

    def cost(t):
        k = light(
            [0.10843, 0.34929, 0.25177, limb, 0.22, 0.13, 0.0107, t, t],
            a[:, 2],
            j,
            duration,
        )
        return np.sum((f - k * (f @ k) / (k @ k)) ** 2)

    ans = minimize_scalar(cost, bounds=(-1.8, 1.8), method="bounded")
    assert ans.success
    return ans.x * 60


def timing(d):
    a = d["near"].astype(float)
    out = []
    for k in sorted(set(a[:, 0])):
        z = a[a[:, 0] == k]
        t = (z[:, 1] * P / 2 + z[:, 2] / 24) / 365.25
        dt = [arrival(z, j, c) for c in (3, 4) for j in (0, 1)]
        out.append([k, np.mean(t), *dt])
    return np.array(out)


def clocks(x):
    # Retain all visits in the ledger. Prefer short exposures over overlapping FFIs.
    k, t, p, s, b, r = x.T
    keep = (k < 0) | (k > 70)
    first = k < 0
    X = np.column_stack([np.ones_like(k), t - 2, (t - 2) ** 2])

    def fit(q, idx, d):
        return np.linalg.lstsq(X[idx, :d], q[idx], rcond=None)[0]

    a = fit(p, first, 2)
    z = fit(p, first, 3)
    f = fit(p, keep, 3)
    years = np.floor(t + 0.2).astype(int)
    delete = np.array([fit(p, keep & (years != y), 3) for y in np.unique(years[keep])])
    ac = 2 * f[2] * 60 * 299792.458 / (365.25 * 86400)
    print(
        "Kepler constant, quadratic", a, z, "at S82", X[k == 82, :2] @ a, X[k == 82] @ z
    )
    print(
        "All primary coefficients",
        f,
        "year deletions",
        delete[:, 2].min(),
        delete[:, 2].max(),
        "acceleration km/s/yr",
        ac,
    )
    print(
        "Other quadratic terms",
        *[fit(q, keep, 3)[2] for q in [s, b, r]],
        fit(p, k < 100, 3)[2]
    )
    print("QLP-SPOC 14,15", p[(k == 14) | (k == 15)] - p[k > 100][:2])
    return a, z, f
