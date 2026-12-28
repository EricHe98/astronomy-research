"""Blind controls, independent sky scale and grouped uncertainty tests."""

import numpy as np

from calibration import ALL, SMOOTH, limit
from lens import PAPER
from motion import bench, ids, plate, project, scale_flux, tracks


def matrix(a, tr, point=False):
    v = np.c_[plate(a), tr["free"], tr["R"]]
    return np.c_[v, tr["S"]] if point else v


def test(a, x, w, theta=3.04, floor=0.2):
    """Partial regression of the along-scan shift on a unit-angle track."""
    e = np.hypot(a[:, 8], floor)
    z = project(w, x, e)
    r = project(a[:, 7], x, e)
    info = np.sum((z / e) ** 2)
    slope = np.sum((r / e) * (z / e)) / info
    resid = r - slope * z
    chi0 = np.sum((r / e) ** 2)
    chi = np.sum((resid / e) ** 2)
    dof = len(z) - x.shape[1] - 1
    return {
        "angle": slope,
        "se": info**-0.5,
        "gain": chi0 - chi,
        "chi": chi,
        "dof": dof,
        "fixed": chi + (theta - slope) ** 2 * info,
        "info": info,
        "r": r,
        "z": z,
        "e": e,
        "resid": resid,
    }


def calibrate(d):
    limit()
    orbit = bench(d["benchmark"])
    print(
        "HD 9939 count, plate, fixed shape, ellipse, delta parallax, axes, inc",
        orbit.round(4),
    )
    assert 1.35 < orbit[5] < 1.60 and abs(orbit[7] - 61.56) < 2
    scans = d["forecast"]
    for p in (PAPER, SMOOTH, ALL):
        b, r = scale_flux(scans, d["g"][:, 0], p)
        print(
            "G lens fraction, absolute residuals 50/90/100",
            round(b, 5),
            np.percentile(abs(r), [50, 90, 100]).round(5),
        )
    b, r = scale_flux(scans, d["g"][:, 0], SMOOTH)
    assert abs(b - 0.22) < 0.001 and np.percentile(abs(r), 90) < 0.014
    assert np.sum(tracks(scans, SMOOTH)["N"] == 5) == 7
    out = []
    for i in range(48):
        a = d[f"field{i}"]
        tr = tracks(a, SMOOTH)
        x = matrix(a, tr)
        # An independently rounded, differently diluted track on actual control
        # scans. Keep every measured outlier and all correlations within a star.
        inject = tracks(a, PAPER, blend=0.25, secondary=0.08)["combined"]
        rec = []
        for scale in [0, 1.52, 3.04, 4.56]:
            sim = a.copy()
            sim[:, 7] += scale * inject
            t = test(sim, x, tr["D"])
            rec.append([t["angle"], np.sign(t["angle"]) * t["gain"]])
        out.append(rec)
    out = np.array(out)
    for k in range(4):
        ang, gain = out[:, k, :].T
        print(
            "field",
            k,
            "angle min/median/max, sd",
            np.round([ang.min(), np.median(ang), ang.max(), ang.std(ddof=1)], 3),
            "signed gain min/median/max, n>=25",
            np.round([gain.min(), np.median(gain), gain.max()], 2),
            sum(gain >= 25),
        )
    return out


def observations():
    tab = np.loadtxt("visits.csv", delimiter=",", dtype=str, skiprows=1)
    a = tab[:, 1:].astype(float)
    d = np.load("field.npz", allow_pickle=False)
    np.testing.assert_array_equal(tab[:, 0], d["predicted_ids"])
    np.testing.assert_allclose(a[:, :7], d["forecast"], rtol=0, atol=2.0e-10)
    return a, d


def subset(a, tr, mask):
    return a[mask], {k: v[mask] for k, v in tr.items()}


def fit(a, tr, point=False, extra=None, floor=0.2):
    x = matrix(a, tr, point)
    if extra is not None:
        x = np.column_stack((x, extra))
    return test(a, x, tr["D"], floor=floor)


def grouped(a, tr, point=False):
    t = a[:, 0]
    result = fit(a, tr, point)
    groups = [ids(t), ids(t, 45), ((t - 7023.5) // 182.625).astype(int)]
    stats = []
    for j, group in enumerate(groups):
        g = np.unique(group)
        score = [fit(*subset(a, tr, group != k), point) for k in g]
        ang = np.array([s["angle"] for s in score])
        jack = np.std(ang) * np.sqrt(len(g) - 1)
        info = (result["z"] / result["e"]) ** 2 / result["info"]
        leverage = max(info[group == k].sum() for k in g)
        print(
            "blocks, max info, angle min/max, jack, min gain",
            len(g),
            np.round(
                [leverage, ang.min(), ang.max(), jack, min(r["gain"] for r in score)], 4
            ),
        )
        stats.append(
            [
                len(g),
                leverage,
                ang.min(),
                ang.max(),
                jack,
                min(r["gain"] for r in score),
            ]
        )
        if j == 0:
            # Randomize the direction of null residuals in whole visit groups.
            # The projected template is orthogonal to every nuisance column.
            parts = np.bincount(
                group, weights=result["r"] * result["z"] / result["e"] ** 2
            )
            rng = np.random.default_rng(16678)
            flips = rng.choice([-1.0, 1.0], (32768, len(parts))) @ parts
            print(
                "one-sided flips", sum(flips >= parts.sum() - 1.0e-10), "of", len(flips)
            )
    return np.array(stats), int(sum(flips >= parts.sum() - 1.0e-10))


def rival(a, tr, search=False):
    """Stress test, allow an unrelated single lens on a free parallax track.

    Give it the binary model's variable source fraction and every free blend
    coefficient too. Fit positions only, with signed amplitude. No photometric
    penalty even if the predicted brightening would be quite wrong.
    """
    from scipy.optimize import differential_evolution

    from motion import coords

    t = a[:, 0]
    e = np.hypot(a[:, 8], 0.2)
    b = matrix(a, tr)
    q = np.linalg.qr(b / e[:, None])[0]
    y = project(a[:, 7], b, e) / e
    sat = coords(a)
    wt = (1 - 0.22 / (0.22 + 0.78 * tr["A"])) / e
    from scipy.optimize import least_squares

    def residual(v, details=False):
        t0, rat, impact, angle, pi = v
        n, u = np.cos(angle), np.sin(angle)
        dt = (t - t0) / np.exp(rat)
        north = dt * n - impact * u + pi * sat[:, 0]
        east = dt * u + impact * n + pi * sat[:, 1]
        r2 = north**2 + east**2
        k = (north * a[:, 4] + east * a[:, 5]) / (r2 + 2) * wt
        z = k - q @ (q.T @ k)
        angle = (y @ z) / (z @ z)
        if details:
            return angle, (r2 + 2) / np.sqrt(r2 * (r2 + 4)), angle * z * e
        return y - angle * z

    def fun(v):
        r = residual(v)
        return r @ r

    bounds = [
        (t.min(), t.max()),
        (np.log(3), np.log(2000)),
        (-4, 4),
        (-np.pi, np.pi),
        (0, 3),
    ]
    # Keep the best basin of the initial search reproducible even if DE
    # trajectories differ across platforms.
    starts = [[7714.5129, 3.5389, 0.9664, 0.3364, 1.1955]]
    if search:
        for seed in (7801, 7802, 7803):
            r = differential_evolution(
                fun, bounds, seed=seed, maxiter=450, tol=2.0e-8, popsize=12
            )
            print("free single search", seed, r.success, round(r.fun, 3), r.x.round(4))
            starts.append(r.x)
    sols = [
        least_squares(
            residual, v, bounds=np.array(bounds).T, x_scale="jac", max_nfev=400
        )
        for v in starts
    ]
    best = min(sols, key=lambda r: r.cost)
    theta, amp, model = residual(best.x, True)
    print("free single chi, parameters, angle", 2 * best.cost, best.x, theta)
    return 2 * best.cost, amp, model


def line(name, r):
    print(
        name,
        np.round(
            [
                r["angle"],
                r["se"],
                r["chi"] + r["gain"],
                r["chi"],
                r["fixed"],
                r["gain"],
            ],
            4,
        ),
        r["dof"],
    )
    return r


def check(a, d):
    tr = tracks(a, SMOOTH)
    base = plate(a)
    primary = line("gravity", fit(a, tr))
    stats, flips = grouped(a, tr)
    line("single+", fit(a, tr, True))
    grouped(a, tr, True)
    line("total", test(a, base, tr["combined"]))
    line("light only", test(a, base, tr["V"] + tr["L"]))
    line("single", test(a, base, tr["V"] + tr["L"] + tr["S"]))
    for p, b, caption in [(PAPER, 0.252, "round"), (ALL, 0.248, "full")]:
        alt = tracks(a, p, b)
        line(caption, fit(a, alt))
    unstable = (
        np.ptp([tracks(a, p)["combined"] for p in (PAPER, SMOOTH, ALL)], axis=0) > 0.02
    )
    for mask, cap in [
        (~unstable, "stable"),
        (tr["N"] == 3, "triples"),
        (a[:, 9] == 9, "nine"),
        (a[:, 0] < 7714, "early"),
        (a[:, 0] >= 7714, "late"),
    ]:
        line(cap, fit(*subset(a, tr, mask)))
    g = d["g"]
    baseline = np.linalg.lstsq(
        np.c_[tr["A"], np.ones(len(a))] / g[:, 0, None], np.ones(len(a)), rcond=None
    )[0].sum()
    line("observed light", fit(a, tracks(a, SMOOTH, obsratio=g[:, 0] / baseline)))
    b = a.copy()
    b[:, 7:9] = a[:, 11:13]
    line("AGIS", fit(b, tr))
    for x in [0.1, 0.3, 0.0]:
        line("floor " + str(x), fit(a, tr, floor=x))
    c = g[:, 2] - g[:, 3]
    ok = np.isfinite(c)
    c -= np.nanmedian(c)
    pa = np.arctan2(a[:, 5], a[:, 4])
    extra = np.c_[
        a[:, 15],
        np.log(g[:, 0] / baseline),
        np.cos(2 * pa),
        np.sin(2 * pa),
        np.cos(3 * pa),
        np.sin(3 * pa),
    ]
    line("chromatic and scan", fit(a, tr, extra=extra))
    line(
        "measured colour",
        fit(*subset(a, tr, ok), extra=np.c_[extra, c, c * a[:, 15]][ok]),
    )
    for shift in [-0.002, 0.002]:
        b = a.copy()
        b[:, 0] += shift
        line(str(shift), fit(a, tracks(b, SMOOTH)))
    for blend in [0.15, 0.18, 0.22, 0.26, 0.30]:
        v = tracks(a, SMOOTH, blend)
        line("light " + str(blend), fit(a, v))
    for ratio in [0, 0.15, 0.39, 0.5]:
        line(
            "secondary " + str(ratio),
            test(a, base, tracks(a, SMOOTH, secondary=ratio)["combined"]),
        )
    xy = tr["east"] * a[:, 5] - tr["north"] * a[:, 4]
    perp = tr["north"] * a[:, 5] - tr["east"] * a[:, 4]
    for alt, word in [
        (xy, "north reflection"),
        (perp, "quarter turn"),
        (-tr["D"], "reverse"),
    ]:
        line(word, test(a, matrix(a, tr), alt))
    v = test(a, np.c_[matrix(a, tr), tr["D"]], perp)
    line("additional rotation", v)
    return primary, stats, flips
