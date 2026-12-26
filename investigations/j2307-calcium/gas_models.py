"""Conditional profile comparisons, with a free nonnegative line strength per observation."""

import sys

import numpy as np
from gas_measure import CA, C, region
from gas_source import LABELS, spectra
from scipy.ndimage import gaussian_filter1d
from scipy.special import log_ndtr, logsumexp
from scipy.stats import qmc

# The four-window analysis uses isolated Pa14 as a test of the other three.
# Set pa=None to compare only the three overlapping features.
MODELS = ["annulus", "single", "pair", "triplet", "paschen", "null"]
LSF = [72.0, 60.0, 72.0, 32.0, 60.0, 60.0]  # approximate instrument sigma in km/s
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
        return dict(log_evidence=0.0, gain_chi2=0.0)
    inv = np.linalg.inv(r["cov"]) / error_factor**2
    rhs = inv @ r["y"]
    scores = []
    gain = 0.0
    parameters = []
    for u in np.array_split(draws, max(1, len(draws) // 512)):
        p, params = profiles(u, r, model, inst)
        # Gaussian integral against a half-normal prior on the mean equivalent width.
        b = p @ rhs
        # Unpenalized improvement over zero for a free, nonnegative amplitude.
        power = np.einsum("ij,ij->i", p @ inv, p)
        gain = max(gain, np.max(np.maximum(b, 0)**2 / power))
        prec = power + 1 / amplitude**2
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
    result = dict(gain_chi2=gain, log_evidence=norm - np.log(len(logs)), ess=1 / (wt @ wt))
    if parameters:
        for key, v in zip(["outer", "inner", "center"], np.concatenate(parameters).T):
            order = np.argsort(v)
            result[key] = np.interp([0.025, 0.16, 0.5, 0.84, 0.975], np.cumsum(wt[order]), v[order])
    return result


def run(power=14, seed=2123, factor=1.0, degree=2, amp=12.0, use=range(6), lsf=1.0, pa=1.0):
    out = {}
    for i, data in enumerate(spectra()):
        if i not in use:
            continue
        r = windows(data, degree=degree, pa=pa)
        u = qmc.Sobol(7, scramble=True, seed=seed + i).random_base2(power)
        out[LABELS[i]] = {key: compare(r, LSF[i] * lsf, u, key, amp, factor) for key in MODELS}
    return out


def pool(out):
    # Shape parameters and strengths can vary between epochs. Only the model family is shared.
    s = np.sum([[d[k]["log_evidence"] for k in MODELS] for d in out.values()], axis=0)
    gain = np.sum([[d[k]["gain_chi2"] for k in MODELS] for d in out.values()], axis=0)
    return dict(delta_log=s - s[0], gain_chi2=gain, delta_chi2=gain[0] - gain)


def ensemble(power=16, seed=2123, factor=1.0, degree=2, lsf=1.0, pa=1.0, refine=True, plot=False):
    """Refine low effective sample sizes. Use fresh scrambles to check precision."""
    out = {}
    for i, data in enumerate(spectra()):
        r = windows(data, degree, pa)
        cap = 20 if refine else power
        engine = qmc.Sobol(7, scramble=True, seed=seed + i)
        draws = engine.random_base2(power)
        row = {}
        for key in MODELS:
            n = power
            while True:
                if len(draws) < 2**n:
                    draws = np.vstack([draws, engine.random_base2(n - 1)])
                fit = compare(r, LSF[i] * lsf, draws[: 2**n], key, 12.0, factor)
                if fit.get("ess", np.inf) >= 100 or n >= cap:
                    break
                n += 1
            fit["power"] = n
            if plot and key in ("annulus", "triplet", "single", "paschen"):
                fit["prediction"] = compare(r, LSF[i] * lsf, draws[: 2**n], key, 12.0, factor, True)
            row[key] = fit
        out[LABELS[i]] = row
    return out


def source_hash():
    """Bind integrations to the actual analysis code and the input spectra."""
    import hashlib
    from pathlib import Path

    from gas_source import hashes

    key = hashlib.sha256()
    for file in ["gas_models.py", "gas_source.py", "gas_measure.py", "gas_lines.py"]:
        key.update(Path(__file__).with_name(file).read_text(encoding="utf-8").encode())
    for name, value in sorted(hashes().items()):
        if name.endswith((".fits", ".fits.gz")):
            key.update(value.encode())
    return key.hexdigest()


def sensitivity():
    import json

    from gas_source import P

    checks = {
        "main": dict(plot=True),
        "scramble": dict(seed=931),
        "weak_Pa14": dict(pa=0.5),
        "triplet_only": dict(pa=None),
        "noise_x1.5": dict(factor=1.5),
        "linear_continuum": dict(degree=1),
        "LSF_x1.35": dict(lsf=1.35),
    }
    digest = source_hash()
    for name, opt in checks.items():
        if name not in ("main", "scramble"):
            opt.update(power=15, refine=False)
        visits = ensemble(**opt)
        result = dict(
            settings=opt,
            epochs=visits,
            all_six=pool(visits),
            strong=pool({LABELS[i]: visits[LABELS[i]] for i in (1, 3, 4)}),
            strong_unselected=pool({LABELS[i]: visits[LABELS[i]] for i in (1, 3)}),
            weak=pool({LABELS[i]: visits[LABELS[i]] for i in (0, 2, 5)}),
            without_selection=pool({k: v for k, v in visits.items() if "SDSS-V" not in k}),
            source_sha=digest,
        )
        (P / ("fit_" + name + ".json")).write_text(
            json.dumps(result, default=lambda x: x.tolist(), allow_nan=False)
        )
        print(
            name,
            np.round(result["strong"]["delta_chi2"], 2),
            np.round(result["strong_unselected"]["delta_chi2"], 2),
            flush=True,
        )


if __name__ == "__main__":
    if sys.argv[1:] == ["ensemble"]:
        sensitivity()
        sys.exit()
    o = run(int(sys.argv[1]) if len(sys.argv) > 1 else 12)
    print(MODELS)
    for label, t in o.items():
        print(
            label,
            "ln",
            np.round([v["log_evidence"] for v in t.values()], 2),
            "annulus ESS",
            round(t["annulus"]["ess"], 1),
            "outer inner",
            np.round([t["annulus"][k][2] for k in ["outer", "inner"]]),
        )
    print(pool(o))
