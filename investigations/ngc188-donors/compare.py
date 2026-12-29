"""Compare the locked predictions with the full WIYN amplitude measurements."""

import numpy as np
from dynamics import catalog, joint, masses
from sky import D, solve, speed
from velocities import seed


def fit_stats(row, f):
    z = f["z"]
    e = np.hypot(z[:, 2], z[:, 3])
    K = z[:, 5]
    primary = row.get("primary", [1.3])[0]
    c = f["c"]
    mf, m = masses(z[:, 0], e, K, c, primary)
    ratio = f["K"] / K
    err = ratio[1:] * D / f["d"][1:] - ratio[0]
    # Keep the measured error about the point value, including boundary draws.
    rms = np.sqrt(np.mean(err**2))
    return mf, m, ratio, rms


def pool(pred, keys, d=D):
    ratios = []
    err = []
    for k in keys:
        f = pred[k]
        R = f["K"] / f["z"][:, 5]
        ratios.append(R[0])
        err.append(np.mean((R[1:] * D / f["d"][1:] - R[0]) ** 2) ** 0.5)
    a = np.array(ratios) * d / D
    err = np.array(err) * d / D
    w = err ** (-2)
    avg = np.average(a, weights=w)
    # Independent measurement scatter and the common distance term.
    stat = w.sum() ** (-0.5)
    total = np.hypot(stat, 0.073 / D * avg)
    return np.array([avg, stat, total, ((a - avg) ** 2 @ w), (avg - 0.7) / total, np.mean(a)])


def stress(row, f):
    z = f["z"][:1]
    m1 = row["primary"][0]
    x = np.array(row["al"])
    a, c, g = solve(x, z, free=True)
    w = seed(row["shape"])[None, :]
    aa, cc, _, _ = solve(x, w)
    _, m = masses(z[0, 0], np.hypot(*z[0, 2:4]), z[0, 5], f["c"][0], np.array([1.1, 1.3, 1.6]))
    val = [
        *m,
        g[0] - f["gain"],
        speed(z, a, c)[0] / z[0, 5],
        speed(w, aa, cc)[0] / row["literature"][0],
    ]
    # The published DR4 fit uses these same photons. No new independent test.
    if "nss" in row:
        _, co, _ = catalog(row)
        val.append(masses(z[0, 0], np.hypot(*z[0, 2:4]), z[0, 5], co, m1)[1])
    else:
        val.append(float("nan"))
    vals = []
    for j in np.unique(np.floor((x[:, 0] - 55197.5) / 182.625)):
        y = x[np.floor((x[:, 0] - 55197.5) / 182.625) != j]
        a, c, _, _ = solve(y, z)
        vals.append(speed(z, a, c)[0] / z[0, 5])
    return np.array([*val, min(vals), max(vals)])


def profile(row):
    info, b, _ = joint(row)
    # Fixed secondary mass. Try both senses of motion and the unconstrained
    # solution. Only a local cost contrast.
    out = []
    for m in [0.5, 0.55, 1.1]:
        scores = []
        for c in [-0.9, 0.0, 0.9, b[4]]:
            start = b.copy()
            start[4] = c
            scores.append(sum(joint(row, m2=m, start=start)[0][-2:]))
        out.append(min(scores) - sum(info[-2:]))
    return np.array(out)


# 2MASS PSC, unique Ks < 15 match inside 1 arcsec, quality AAA and contamination flags 000.
# The fifth retained object (4348) already has an ultraviolet white dwarf detection.
KS = {
    4581: ("00455675+8517296", 12.891, 0.030),
    4970: ("00471341+8516398", 13.051, 0.035),
    5434: ("00485459+8512366", 13.410, 0.035),
    8104: ("00401555+8503482", 14.492, 0.083),
}
# Mamajek's 2022.04.16 field-dwarf sequence, M1.5V to M0V.
# Mass in solar units, absolute Gaia G, absolute 2MASS Ks.
DWARFS = np.array([[.47, 8.98, 5.75], [.50, 8.82, 5.64],
                   [.54, 8.44, 5.36], [.57, 8.16, 5.15]])


def red_dwarfs(d, predictions, shift=0.0):
    """Could ordinary stars of the measured masses hide in the photocenters?"""
    observed, errors, rival, lines = [], [], [], []
    for k in [4348, *KS]:
        row, f = d[k], predictions[k]
        _, m, ratio, err = fit_stats(row, f)
        observed.append(ratio[0])
        errors.append(err)
        if k == 4348:
            rival.append(1.0)
            continue
        assert DWARFS[0, 0] <= m[0] <= DWARFS[-1, 0]
        absolute = np.array([np.interp(m[0], DWARFS[:, 0], band) for band in DWARFS[:, 1:].T])
        mag = absolute + 5*np.log10(100*D) + np.array([0.24, 0.03]) + shift
        light = 10**(-0.4*(mag - [row["g"], KS[k][1]]))
        mass_fraction = m[0] / (row["primary"][0]+m[0])
        rival.append(abs(1-light[0]/mass_fraction))
        lines.append([*light, rival[-1], f["z"][0, 5]/mass_fraction])
    # Descriptive residuals conditional on the measured central masses.
    # Do not count this as independent data or use it to identify the stars.
    obs = np.array(observed)
    var = np.square(errors)
    cov = np.diag(var) + np.outer(obs, obs)*(0.073/D)**2
    contrasts = [obs - 1, obs - rival, obs - 0.7]
    costs = [r @ np.linalg.solve(cov, r) for r in contrasts]
    return np.array(lines), np.r_[np.average(rival, weights=1/var), costs]
