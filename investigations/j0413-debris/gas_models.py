"""Conditional profile comparisons, with a free nonnegative line strength per observation."""

import numpy as np
from gas_measure import CA, C, region
from scipy.ndimage import gaussian_filter1d
from scipy.special import log_ndtr, logsumexp
from scipy.stats import qmc

# The four-window analysis uses isolated Pa14 as a test of the other three.
# Set pa=None to compare only the three overlapping features.
MODELS = ["annulus", "single", "pair", "triplet", "paschen", "null"]
# Hydrogen wavelengths in vacuum from the reduced-mass Rydberg formula.
H = 1.0e10 / (10967758.34 * (1 / 9.0 - 1.0 / np.array([16.0, 15.0, 13.0]) ** 2))


P14 = 1.0e10 / (10967758.34 * (1 / 9.0 - 1 / 14.0**2))


def windows(data, degree=2, pa=1.0):
    if pa is None:
        return region(data, degree=degree)
    r = region(data, centers=np.sort(np.r_[CA, P14]), degree=degree)
    r["j"] = np.array([0, 1, 3, 2])[r["j"]]
    r["pa"] = pa
    # Unknown photospheric strength near Pa14. Marginalize a Gaussian profile
    # of signed EW 0 +/- 2 Angstrom (same allowance in all four-window fits).
    sigma = 230.0 * P14 / C
    shape = (
        (r["j"] == 3) * np.exp(-0.5 * ((r["w"] - P14) / sigma) ** 2) / (np.sqrt(2 * np.pi) * sigma)
    )
    r["cov"] += 4.0 * np.outer(shape, shape)
    return r


def profiles(u, r, model, inst):
    # Projected velocities at the inner and outer edges, with unknown inclination.
    a, b, c, d, e, f, g = u.T
    v = r["v"]
    j = r["j"]
    if model == "paschen":
        v = C * (r["w"] / np.r_[H, P14][j] - 1.0)
    origin = (a - 0.5) * 240.0
    sm = np.hypot(inst, r["step"] / 8544 * C / np.sqrt(12))
    # Generate intrinsic line profiles on a finer common velocity grid.
    grid = np.arange(-1750.0, 1751.0, 10.0)
    if model in ("annulus", "paschen"):
        outer = 130 + 410 * b
        inner = outer + (850 - outer) * c
        # Project a circular, optically thin annulus with surface emissivity r^-3.
        # This is uniform area density in the two-dimensional velocity plane.
        z = grid[None, :] - origin[:, None]
        p = np.sqrt(np.maximum(inner[:, None] ** 2 - z * z, 0)) - np.sqrt(
            np.maximum(outer[:, None] ** 2 - z * z, 0)
        )
        p *= 1.0 + (1.6 * d[:, None] - 0.8) * z / inner[:, None]
        sigma = np.hypot(sm, 15 + 25 * np.floor(e * 4))
        for s in np.unique(sigma):
            take = sigma == s
            p[take] = gaussian_filter1d(p[take], s / 10, axis=1, mode="constant")
        # Integrate each profile over its grid before interpolation. All models
        # below have the same prior on the total line area before window truncation.
        p /= 10 * p.sum(axis=1, keepdims=True)
        x = (v - grid[0]) / 10
        lo = np.floor(x).astype(int)
        p = p[:, lo] * (1.0 - (x - lo)) + p[:, lo + 1] * (x - lo)
        pars = [outer, inner, origin]
    else:

        def bell(mu, sigma):
            sig = np.hypot(sigma[:, None], sm)
            return np.exp(-0.5 * ((v - mu[:, None]) / sig) ** 2) / (np.sqrt(2 * np.pi) * sig)

        if model == "single":
            p = bell((a - 0.5) * 1200, 10 + b * 490)
        if model == "pair":
            p = d[:, None] * bell((a - 0.5) * 1400, 5 + 85 * b) + (1 - d[:, None]) * bell(
                (c - 0.5) * 1400, 5 + 85 * e
            )
        if model == "triplet":
            # Phenomenological central plus two symmetric components, not a Zeeman synthesis.
            k = 100 + 520 * b
            wid = 10 + 145 * c
            mid = 0.15 + 0.60 * d[:, None]
            p = mid * bell(origin, wid) + 0.5 * (1 - mid) * (
                bell(origin - k, wid) + bell(origin + k, wid)
            )
        pars = []
    # 1:1:1 with a factor of two range in each outside line relative to the middle.
    ratio = np.column_stack([2 ** (2 * f - 1), np.ones_like(a), 2 ** (2 * g - 1)])
    ratio /= ratio.mean(1, keepdims=True)
    relative = r.get("pa", 0.0) if model == "paschen" else 0.0
    ratio = np.column_stack([ratio, np.full(len(u), relative)])
    wavelengths = np.r_[H if model == "paschen" else CA, P14]
    return p * ratio[:, j] * C / wavelengths[j], pars


def compare(r, inst, draws, model, amplitude=12.0, error_factor=1.0, predict=False):
    if model == "null":
        return dict(log_evidence=0.0)
    inv = np.linalg.inv(r["cov"]) / error_factor**2
    rhs = inv @ r["y"]
    scores = []
    parameters = []
    for u in np.array_split(draws, max(1, len(draws) // 512)):
        p, params = profiles(u, r, model, inst)
        # Gaussian integral against a half-normal prior on the mean equivalent width.
        b = p @ rhs
        prec = np.einsum("ij,ij->i", p @ inv, p) + 1 / amplitude**2
        z = b / np.sqrt(prec)
        scores.append(0.5 * z * z + log_ndtr(z) + np.log(2 / amplitude) - 0.5 * np.log(prec))
        if params:
            parameters.append(np.stack(params, axis=1))
    logs = np.concatenate(scores)
    norm = logsumexp(logs)
    wt = np.exp(logs - norm)
    if predict:
        # Deterministic stratified resampling for display only, followed by
        # the conditional mean of a normal amplitude truncated below at zero.
        ii = np.searchsorted(np.cumsum(wt), (np.arange(2048) + 0.5) / 2048)
        p, _ = profiles(draws[ii], r, model, inst)
        prec = np.einsum("ij,ij->i", p @ inv, p) + 1 / amplitude**2
        z = (p @ rhs) / np.sqrt(prec)
        amp = (z + np.exp(-0.5 * z * z - 0.5 * np.log(2 * np.pi) - log_ndtr(z))) / np.sqrt(prec)
        return (amp @ p) / len(amp)
    result = dict(log_evidence=norm - np.log(len(logs)), ess=1 / (wt @ wt))
    if parameters:
        for key, v in zip(["outer", "inner", "center"], np.concatenate(parameters).T):
            order = np.argsort(v)
            result[key] = np.interp([0.025, 0.16, 0.5, 0.84, 0.975], np.cumsum(wt[order]), v[order])
    return result


def linefits(data, power=17):
    import numpy as np

    output = {}
    for label, seed, factor, degree, pa, inst in [
        ("main", 2123, 1.0, 2, 1.0, 54.0),
        ("scramble", 10549, 1.0, 2, 1.0, 54.0),
        ("linear", 2123, 1.0, 1, 1.0, 54.0),
        ("noise", 2123, 1.5, 2, 1.0, 54.0),
        ("paschen", 2123, 1.0, 2, 0.5, 54.0),
        ("resolution", 2123, 1.0, 2, 1.0, 75.0),
    ]:
        r = windows(data, degree, pa)
        fits = {}
        for name in MODELS:
            n = power if label in ["main", "scramble"] else power - 2
            if name in ("triplet", "pair") and label not in ["linear", "noise"]:
                n += 4
            u = qmc.Sobol(7, scramble=True, seed=seed).random_base2(n)
            fits[name] = compare(r, inst, u, name, error_factor=factor)
            fits[name]["power"] = n
        delta = np.array([v["log_evidence"] for v in fits.values()])
        mass = {}
        for prior, key in [(0.2, "nominal"), (0.01, "skeptical")]:
            p = np.r_[prior, np.full(5, (1 - prior) / 5)]
            mass[key] = np.exp(delta + np.log(p) - logsumexp(delta + np.log(p)))
        output[label] = dict(fits=fits, weights=mass)
        if label == "main":
            output[label]["pred"] = {
                k: compare(
                    r,
                    inst,
                    qmc.Sobol(7, scramble=True, seed=seed).random_base2(fits[k]["power"]),
                    k,
                    predict=True,
                )
                for k in ["annulus", "triplet", "paschen"]
            }
            output[label]["axis"] = {k: r[k] for k in ["v", "w", "j", "y", "cov"]}
        print(label, delta.round(3), [round(v.get("ess", -1)) for v in fits.values()], flush=True)
    return output
