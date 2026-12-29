"""Empirical control experiments for inclinations and gains. No Gaia NSS orbit inputs."""

import numpy as np

from motion import fit, masses, model, split

# Eclipse solutions used only after the astrometric fits.
# KIC -> (component masses, inclination, Kepler light ratio)
TRUTH = {
    8410637: (1.557, 1.322, 89.602, 1 / 9.927),
    7037405: (1.170, 1.110, 88.469, 0.06219),
    9540226: (1.378, 1.002, 89.43, 0.020607),
    9970396: (1.178, 1.003, 89.437, 0.056344),
}


def simulate(x, r, amp, ci, n=256, seed=4101, return_beta=False):
    """Rotate the sky node, retain real dates and block-correlated residual noise.
    Inputs amp (mas), cosine are arrays of n injections or scalars.
    """
    seed = np.random.SeedSequence([seed, int(r.KIC)])
    rng = np.random.default_rng(seed)
    tr = split(x)
    sig = np.hypot(x[:, 4], 0.15)
    a = model(x, r, "free")
    # Use an independent direct position projection for mock stars.
    time = x[:, 0] + 2450000
    m = 2 * np.pi * ((time - r.tp) / r.P % 1)
    e = m.copy()
    for _ in range(60):
        e = m + r.e * np.sin(e)
    nu = np.arctan2(np.sqrt(1 - r.e * r.e) * np.sin(e), np.cos(e) - r.e)
    lon = (nu + r.w)[:, None]
    theta = np.deg2rad(x[:, 1, None]) - rng.uniform(0, 2 * np.pi, n)
    orbit = (
        amp
        * (1 - r.e * np.cos(e[:, None]))
        * (np.cos(lon) * np.cos(theta) + ci * np.sin(lon) * np.sin(theta))
    )
    labels, ix = np.unique(np.floor((time - time.min()) / 91.3125), return_inverse=True)
    resid = x[:, 3] - fit(x, r).pred
    # Flipping residual blocks breaks the original LS orthogonality to the orbit.
    y = orbit + resid[:, None] * rng.choice([-1, 1], size=(len(labels), n))[ix]

    def solve(design, keep):
        beta = np.linalg.pinv(design[keep] / sig[keep, None]) @ (
            y[keep] / sig[keep, None]
        )
        return ((y - design @ beta) / sig[:, None]) ** 2, beta

    gains = []
    for keep in (tr, np.ones(len(x), bool)):
        p, _ = solve(a[:, :5], keep)
        q, b = solve(a, keep)
        gains.append((p[keep] - q[keep]).sum(0))
        if keep is tr:
            gains.append((p[~keep] - q[~keep]).sum(0))
    passed = (gains[0] > 25) & (gains[1] > 0) & (gains[2] > 40)
    s = np.linalg.svd(b[5:].T.reshape(n, 2, 2), compute_uv=False)
    incl = np.rad2deg(np.arccos(np.minimum(1, s[:, 1] / s[:, 0])))
    if return_beta:
        return passed, incl, s[:, 0], b
    return passed, incl, s[:, 0]


def benchmarks(d, z):
    print(
        "KIC N gain incl mass1 mass2 a_mas plx lock_penalty lock_incl lock_M1 lock_M2"
    )
    count = 0
    truth = []
    for r in d.itertuples():
        if r.KIC not in TRUTH:
            continue
        x = z[str(r.KIC)]
        if len(x) < 24:
            print(r.KIC, "unavailable", len(x))
            continue
        single = fit(x, r, "base")
        a = fit(x, r)
        b = fit(x, r, "locked")
        gain = single.chi - a.chi
        count += int(a.inc >= 70 and gain > 25)
        m1, m2, i, fr = TRUTH[r.KIC]
        q = m2 / (m1 + m2)
        predicted = (
            (q - fr / (1 + fr)) * (r.a1 + r.a2) / 499.004784 / np.sin(np.deg2rad(i))
        )
        print(
            r.KIC,
            len(x),
            np.round(
                [
                    gain,
                    a.inc,
                    *masses(r, a.ci),
                    a.axis,
                    a.plx,
                    b.chi - a.chi,
                    b.inc,
                    *masses(r, b.ci),
                ],
                3,
            ),
        )
        print(
            "expected / recovered AU",
            np.round([predicted, a.axis / a.plx], 3),
            "true masses",
            m1,
            m2,
        )
        for amp, angle in [
            (0, 0),
            (0.15, 70),
            (0.3, 25),
            (0.3, 60),
            (0.3, 85),
            (0.6, 60),
        ]:
            win, inc, _ = simulate(
                x,
                r,
                amp,
                np.cos(np.deg2rad(angle)),
                seed=1700 + angle + round(amp * 100),
            )
            truth.append(
                [
                    amp,
                    angle,
                    win.sum(),
                    np.median(abs(inc - angle)),
                    np.percentile(abs(inc - angle), 84),
                ]
            )
    print("recovered benchmarks", count)
    if truth:
        samples = np.asarray(truth).reshape(-1, 6, 5)
        print(
            "amp, inclination, passes, medians of errors and upper errors, trials per case",
            256 * len(samples),
        )
        print(
            np.c_[
                samples[0, :, :2],
                samples[:, :, 2].sum(0),
                np.median(samples[:, :, 3:], axis=0),
            ].round(2)
        )
    return count


def coverage(x, r, angle, amp=0.3, n=256):
    """Conditional interval check, actual scan geometry, injected .15 mas floor.

    Called with the science-star cadence and measured axis for each retained
    pair, and with fixed .30 mas on the historical giant controls. Fold the
    tilt because the retrieval tests mass, invariant under i -> 180 - i.
    Same independent sky projection as simulate. Add independent floor noise
    in coefficient space, then propagate 256 fresh draws for each mock.
    """
    rng = np.random.default_rng([902, angle, int(r.KIC)])
    _good, _angles, _, beta = simulate(
        x, r, amp, np.cos(np.deg2rad(angle)), n=n, seed=6191 + angle, return_beta=True
    )
    a = model(x, r)
    err = np.hypot(x[:, 4], 0.15)
    l = np.linalg.cholesky(np.linalg.inv((a.T / err**2) @ a)[5:, 5:])
    center = beta[5:].T + rng.normal(size=(n, 4)) @ l.T
    y = center[:, None, :] + rng.normal(size=(n, 256, 4)) @ l.T
    sig = np.linalg.svd(y.reshape(-1, 2, 2), compute_uv=False)
    inc = np.rad2deg(np.arccos(np.minimum(1, sig[:, 1] / sig[:, 0]))).reshape(n, -1)
    lo, hi = np.percentile(inc, [16, 84], axis=1)
    return np.sum((lo <= angle) & (angle <= hi))
