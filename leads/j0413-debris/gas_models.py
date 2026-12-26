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
    if model == "magnetic":
        return magnetic(u, r, sm, r.get("field_step", 0.25))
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
        keys = (
            ["field_T", "cos_angle", "sigma", "center"]
            if model == "magnetic"
            else ["outer", "inner", "center"]
        )
        for key, v in zip(keys, np.concatenate(parameters).T):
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
        ("no_pa14", 2123, 1.0, 2, None, 54.0),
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
        for prior, key in [(1 / len(MODELS), "nominal"), (0.01, "skeptical")]:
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
            output[label]["axis"] = {k: r[k] for k in ["v", "w", "j", "y", "cov", "flux_ratio"]}
        print(label, delta.round(3), [round(v.get("ess", -1)) for v in fits.values()], flush=True)
    return output


# Retrospective magnetic alternative. NIST Ca II term energies in cm^-1.
# Work in the uncoupled |m_L,m_S> basis, conserving total M in each block.
# Field in tesla. Linear magnetic Hamiltonian, exact mixing within each term.
from functools import lru_cache


def term(L, low, high, B):
    A = (high - low) / (L + 0.5)
    states = []
    for M in np.arange(-L - 0.5, L + 1):
        spin = np.array([s for s in [0.5, -0.5] if abs(M - s) <= L])
        ml = M - spin
        energy = (
            high - A * L / 2 + A * ml * spin + 0.46686448 * B[:, None] * (ml + 2.0023193 * spin)
        )
        h = energy[:, :, None] * np.eye(len(spin))
        if len(spin) == 2:
            h[:, 0, 1] = h[:, 1, 0] = A * 0.5 * np.sqrt(L * (L + 1) - ml[0] * (ml[0] + 1))
        E, U = np.linalg.eigh(h)
        for i in range(len(spin)):
            states.append((M, i == len(spin) - 1, E[:, i], dict(zip(spin, U[:, :, i].T))))
    return states


@lru_cache(None)
def patterns(step=0.25):
    B = np.arange(0, 60 + step / 2, step)
    p = term(1, 25191.518, 25414.414, B)
    d = term(2, 13650.20, 13710.89, B)
    out = [[], [], [], []]
    for M, upper, E, u in p:
        for N, lower, F, v in d:
            q = N - M
            if abs(q) > 1 or (not upper and lower):
                continue  # Omit the weak field-induced forbidden fourth line outside the windows.
            j = 2 if not upper else int(lower)
            amp = np.zeros_like(B)
            for spin in u.keys() & v.keys():
                m = abs(N - spin)
                cg = (
                    1
                    if m == 2
                    else 1 / np.sqrt(2)
                    if m == 1
                    else np.sqrt(2 / 3)
                    if M == spin
                    else 1 / np.sqrt(6)
                )
                amp += u[spin] * v[spin] * cg
            out[j].append((abs(q), 1e8 / (E - F), amp**2))
        if upper:
            for spin, vec in u.items():
                out[3].append(
                    (abs(M - spin), 1e8 / (E - 0.46686448 * B * 2.0023193 * spin), vec**2)
                )
    ratio = np.array([sum(a[2][0] for a in group) for group in out[:3]])
    assert np.allclose(ratio / ratio[0], [1, 9, 5])
    assert np.allclose([group[0][1][0] for group in out[:3]], CA, atol=0.05, rtol=0)
    return out


def components(j, field, mu, step=0.25):
    # Linear interpolation in B. Stokes I pi and sigma angle factors.
    n = np.minimum((field / step).astype(int), int(60 / step) - 1)
    r = field / step - n

    def sample(z):
        return (1 - r) * z[n] + r * z[n + 1]

    lines = patterns(step)[j]
    lam = np.stack([sample(x) for _, x, _ in lines])
    weights = np.stack([sample(a) * ((1 + mu**2) / 2 if q else 1 - mu**2) for q, _, a in lines])
    return lam, weights / weights.sum(0)


def magnetic(u, r, sm, step):
    a, b, c, d, e, f, g = u.T
    origin = (a - 0.5) * 240.0
    field = b * 60.0
    width = 10 + 145 * c
    sig = np.hypot(sm, width)[:, None]
    ratio = np.stack([2 ** (2 * f - 1), np.ones_like(a), 2 ** (2 * g - 1)])
    ratio /= ratio.mean(0)
    wave = r["w"]
    model = np.zeros((len(u), len(wave)))
    for j in range(3):
        lam, wt = components(j, field, d, step)
        # Include spill into adjacent windows, retaining the full line normalization.
        region = np.abs(wave - CA[j]) < 65
        v = C * (wave[region] / CA[j] - 1) - origin[:, None]
        block = np.zeros_like(v)
        for shift, strength in zip(C * (lam / CA[j] - 1), wt):
            block += strength[:, None] * np.exp(-0.5 * ((v - shift[:, None]) / sig) ** 2)
        model[:, region] += block * ratio[j, :, None] * C / (CA[j] * sig * np.sqrt(2 * np.pi))
    return model, [field, d, width, origin]


def absorption_test(data, full=True):
    # Profile likelihood, independent absorption velocity and intrinsic broadening.
    # Deliberately allow the angular dependence to differ from the emission region.
    from scipy.optimize import least_squares

    w, y, iv, _ = data
    out = {}
    for label, center, window, lsf in [
        ("K", 3934.78, 21, 0.94),
        ("Ha", 6564.61, 30, 1.48),
        ("Hb", 4862.68, 26, 1.1),
    ]:
        ok = (abs(w - center) < window) & (iv > 0)
        z = w[ok] - center
        f = y[ok]
        side = abs(z) > window * 0.6
        slope = np.polyfit(z[side], f[side], 1, w=np.sqrt(iv[ok][side]))
        scale = max(
            1,
            np.sqrt(
                np.sum((np.polyval(slope, z[side]) - f[side]) ** 2 * iv[ok][side])
                / (side.sum() - 2)
            ),
        )
        weight = np.sqrt(iv[ok]) / scale
        base = np.polyval(slope, z)

        def best(B, mu=None, wings=False):
            if label == "K":
                lam, a = components(3, np.array([B]), np.array([0.0]))
                b = components(3, np.array([B]), np.array([1.0]))[1]
                offset = lam[:, 0] - center
            else:
                offset = np.arange(-1, 2) * 0.46686448 * B * center**2 / 1e8
                a, b = np.array([[0.25, 0.5, 0.25], [0.5, 0, 0.5]])[:, :, None]

            def loss(x):
                pos, width, depth, ang, level, tilt = x[:6]
                if mu is not None:
                    ang = mu**2
                profile = np.exp(-0.5 * ((z[None, :] - pos - offset[:, None]) / width) ** 2)
                core = depth * (((1 - ang) * a + ang * b).ravel() @ profile)
                wing = x[6] / (1 + ((z - pos) / x[7]) ** 2) if wings else 0.0
                return weight * (f - base - level - tilt * z + core + wing)

            fits = [
                least_squares(
                    loss,
                    [s, 3.0, max(0, base.mean() - f.min()), 0.3, 0, 0] + ([1, 7] if wings else []),
                    bounds=(
                        [-4, lsf, 0, 0, -np.inf, -np.inf] + ([0, 3] if wings else []),
                        [4, 14, 2 * base.mean(), 1, np.inf, np.inf]
                        + ([2 * base.mean(), 18] if wings else []),
                    ),
                )
                for s in ((-3.0, 0.0, 3.0) if B and full else [0.0])
            ]
            res = min(fits, key=lambda v: v.cost)
            if mu is not None:
                res.x[3] = mu**2
            return [B, 2 * res.cost, *res.x]

        rows = np.array([best(B) for B in (np.arange(0, 61, 2) if full else [0, 32])])
        out[label] = dict(
            scale=scale,
            lsf=lsf,
            columns="T chi2 shift_A sigma_A depth angle_mix intercept slope",
            grid=rows,
            aligned=best(32, 0.95),
            with_wings=[best(0, wings=True), best(32, wings=True), best(32, 0.95, True)],
        )
    return out


def stress(data, profiles, power=18):
    out = {}
    for name, seed, degree, factor, step in [
        ("main", 441, 2, 1, 0.25),
        ("scramble", 3894, 2, 1, 0.125),
        ("linear", 441, 1, 1, 0.25),
        ("noise", 441, 2, 1.5, 0.25),
    ]:
        r = windows(data, degree)
        n = power if name in ("main", "scramble") else power - 2
        u = qmc.Sobol(7, scramble=True, seed=seed).random_base2(n)
        r["field_step"] = step
        fit = compare(r, 54, u, "magnetic", error_factor=factor)
        logs = np.r_[
            [profiles[name]["fits"][k]["log_evidence"] for k in MODELS], fit["log_evidence"]
        ]
        priors = np.array([1 / (len(MODELS) + 1), 0.01])
        odds = np.log(priors / (1 - priors)) + np.log(6) + logs[0] - logsumexp(logs[1:])
        out[name] = dict(
            fit=fit, power=n, seed=seed, step=step, ring_weights=1 / (1 + np.exp(-odds))
        )
        if name == "main":
            out[name]["pred"] = compare(r, 54, u, "magnetic", predict=True)
    out["absorption"] = absorption_test(data)
    r = region(data)
    for j in range(3):
        take = r["j"] != j
        sub = {k: r[k][take] for k in ["v", "j", "y", "dl"]}
        sub["cov"] = r["null_cov"][take][:, take]
        pred = np.exp(-0.5 * ((sub["v"][:, None] - [-450, 450]) / 155) ** 2).sum(1)
        wt = pred / np.diag(sub["cov"])
        out["without_" + str(j)] = (wt @ sub["y"]) / np.sqrt(wt @ sub["cov"] @ wt)
    return out
