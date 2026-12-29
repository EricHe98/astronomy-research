"""Retrospective timing, color, coherence and visibility checks."""

import numpy as np
from scipy.stats import t as student

from obtain import REF, SECTORS, STAR, read
from waves import (
    AMPLITUDE,
    HST,
    SHIFT,
    T0,
    Design,
    F,
    N,
    P,
    basis,
    blank,
    predict,
    projection,
    size,
)


def local(curves, interval, *, asymmetry=False):
    """Fit short intervals separately, allowing one occultation trapezoid per orbit.
    Project the same physical template and nuisance functions against the light.
    """
    a, b = interval
    v = []
    for s, (t, y) in curves.items():
        cycles = np.floor((t - T0 - a) / P)
        phase = t - T0 - cycles * P
        for n in np.unique(cycles):
            use = (n == cycles) & (phase >= a) & (phase < b)
            if use.sum() < 0.5 * (b - a) * 720:
                continue
            h = phase[use]
            # Half duration about 0.08 d. Let depth float freely.
            eclipse = np.clip((0.08 - abs(h - 1.09721)) / 0.015, 0, 1)
            x = np.column_stack((np.vander(h - h.mean(), 4), eclipse))
            if asymmetry:
                x = np.column_stack(
                    (x, (abs(h - 1.09721) < 0.09) * np.sign(h - 1.09721))
                )
            arr = np.column_stack((y[use], basis(t[use])))
            r = arr - x @ np.linalg.lstsq(x, arr, rcond=None)[0]
            v.append((s, n, r[:, 0], r[:, 1:]))

    def calc(rows):
        y = np.concatenate([g[2] for g in rows])
        u = np.vstack([g[3] for g in rows])
        p = u @ HST
        return np.r_[y @ p / (p @ p), np.linalg.lstsq(u, y, rcond=None)[0]]

    def err(vals):
        return np.std(vals, axis=0) * np.sqrt(len(vals) - 1)

    out = calc(v)
    sectors = np.unique([g[0] for g in v])
    time = np.unique([g[1] for g in v])
    errs = [
        err([calc([g for g in v if g[j] != key]) for key in keys])
        for j, keys in enumerate([sectors, time])
    ]
    return len(time), sum(len(g[2]) for g in v), out, np.max(errs, axis=0)


def amplitude_check(curves):
    models = [Design(a) for a in curves.values()]
    v = np.stack([d.solve() for d in models])

    # Neither phase nor suppression of only one frequency can evade this norm test.
    def rms(a):
        return np.sqrt(np.mean(size(a) ** 2, axis=0))

    off, ok = blank()
    base = np.array([d.scan(off) for d in models])
    ref = rms(base)
    # Random phases, explicitly allowing a different phase in every sector and mode.
    rng = np.random.default_rng(2459204)
    phi = rng.uniform(0, 2 * np.pi, (len(v), len(off), 2))
    strength = np.array([23.0, 29.0])
    injected = base + (
        np.stack([np.cos(phi), np.sin(phi)], axis=3) * strength[None, None, :, None]
    ).reshape(base.shape)
    # The injected component uses the same sampled sines. Verify linearity separately.
    for model in models:
        interp = np.mean([predict(model.t + d / 86400) for d in [-1, 0, 1]], axis=0)
        x = model.project(basis(model.t))
        fit = np.linalg.lstsq(x, model.y + model.project(interp), rcond=None)[0]
        np.testing.assert_allclose(fit, model.solve() + HST, atol=0.0001)
    print(
        "rms target, noise median, joint 95% radius and max",
        rms(v),
        np.median(ref[ok], axis=0),
        np.percentile(ref.max(1), 95),
        ref.max(),
    )
    print(
        "off-grid rms at least observed, minimum planted rms",
        np.sum(ref[ok] >= rms(v), axis=0),
        np.min(rms(injected), axis=0),
    )
    print(
        "off-grid template projections",
        np.percentile(projection(base.mean(0)[ok]), [0, 2.5, 50, 97.5, 100]),
    )
    # Check each literal frequency convention, then allow the Spitzer frequencies to vary.
    for freq in [
        F,
        N / 5.6334675,
        N / 5.6335158,
        N / 5.6333988217,
        np.array([162.335, 186.976]) * 0.0864,
        (N + 0.006) / P,
    ]:
        c = np.array([m.solve(freq) for m in models])
        print("frequency /d, amplitude, rms", freq, size(c.mean(0)), rms(c))
    grid = np.linspace(-3, 3, 121)
    # Use a separate offset series per peak; neighboring mode held at nominal for each fit.
    for i in range(2):
        freqs = np.array([162.335, 186.976]) * 0.0864
        delta = [0.015, 0.013][i] * 0.0864
        m = np.eye(2)[i]
        values = [
            size(np.mean([model.solve(freqs + x * delta * m) for model in models], 0))[
                i
            ]
            for x in grid
        ]
        print(
            "Spitzer interval, amplitude max and grid step /d",
            i,
            max(values),
            delta * 0.05,
        )
    return v, base


def robustness(data, v, base):
    for kind in ("PDCSAP", "SAP"):
        for kw in (
            [
                {},
                {"block": 0.75},
                {"block": 1.5},
                {"block": 2},
                {"origin": 0.5},
                {"clip": True},
                {"degree": 2},
                {"primary": 0.24, "secondary": 0.27},
                {"primary": 0.13, "secondary": 0.13},
                {"secondary": 0.0},
            ]
            if kind == "PDCSAP"
            else [{}, {"clip": True}]
        ):
            a = np.array(
                [
                    Design(z, **kw).solve()
                    for z in read(data, STAR, SECTORS, kind).values()
                ]
            )
            print(
                kind,
                kw,
                "amplitudes, scale, sector SE",
                size(a.mean(0)),
                projection(a.mean(0)),
                projection(a).std(ddof=1) / np.sqrt(6),
            )
    refs = np.stack(
        [[Design(c).solve() for c in read(data, tic, SECTORS).values()] for tic in REF]
    )
    corrected = v - refs.mean(0)
    print(
        "difference from field mean",
        size(corrected.mean(0)),
        projection(corrected.mean(0)),
        np.std(projection(corrected), ddof=1) / np.sqrt(6),
    )
    campaign = v.reshape(3, 2, 4).mean(1)
    print("omit campaign scales", projection((campaign.sum(0) - campaign) / 2))
    # Same nominal clock, conservative substitution of three campaigns for six sectors.
    print(
        "campaign Student width retaining larger scatter",
        student.ppf(0.975, 2)
        * max(
            projection(v).std(ddof=1) / np.sqrt(6),
            projection(campaign).std(ddof=1) / np.sqrt(3),
        ),
    )


def transfer_grid(curves, base):
    """Retrospective marginal error stress test. No joint HST covariance assumed."""
    from itertools import product

    from assess import scores

    # Refit both modes and every orbit deletion at each clock. Keep masks and
    # the empirical background sample common to all these nearby templates.
    off, ok = blank()
    assert base.shape == (6, len(off), 4)
    refs = base.mean(0)
    limits = []
    for dp in (-6.4e-7, 0, 6.4e-7):
        freq = N / (P + dp)
        v, _, jk, _ = scores(curves, freq, nearby_mean=refs)
        blocks = v.reshape(3, 2, 4).mean(1)
        for i, j, k, l, m in product([-1, 0, 1], repeat=5):
            amp = AMPLITUDE + 5 * np.array([i, j])
            phi = (
                2
                * np.pi
                * freq
                * (SHIFT + np.array([0.05 * k, 0.04 * l]) / 24 - 0.00014 * m)
            )
            w = np.column_stack((amp * np.cos(phi), -amp * np.sin(phi))).ravel()
            w /= w @ w
            scale = v @ w
            sigma = max(
                scale.std(ddof=1) / np.sqrt(6),
                (blocks @ w).std(ddof=1) / np.sqrt(3),
                (jk @ w).std() * np.sqrt(len(jk) - 1),
                np.linalg.norm(refs[ok] @ w) / np.sqrt(sum(ok) - 1),
                np.linalg.norm(refs @ w) / np.sqrt(len(off) - 1),
            )
            pad = max(
                student.ppf(0.975, 2) * sigma,
                np.percentile(abs(refs[ok] @ w), 95),
                np.percentile(abs(refs @ w), 95),
            )
            limits.append([scale.mean(), scale.mean() - pad, scale.mean() + pad])
    print(
        "Template stress grid size, min, max",
        len(limits),
        np.min(limits, 0),
        np.max(limits, 0),
    )
    return np.array(limits)


def contrast():
    # First-order fractional blackbody response d log B_lambda / d log T.
    x = 14387.77 / (6380 * np.array([0.8, 1.4, 4.5]))
    temp = x / (-np.expm1(-x))
    print("Planck response, .8/1.4 and .8/4.5", temp, temp[0] / temp[1:])
    # A complex, achromatic term plus a temperature term gives
    # z(4.5) = (1+r) z(1.4) - r z(.8). Illustrative, not a mode atmosphere.
    r = (temp[1] - temp[2]) / (temp[0] - temp[1])
    print(
        "Cancellation example r, predicted Spitzer amplitudes at zero optical, minimum optical at published central values",
        r,
        (1 + r) * AMPLITUDE,
        abs((1 + r) * AMPLITUDE - [35, 28]) / r,
    )
    # Example dimensionless eccentric quadrupole driving term. Integrate in mean anomaly.
    m = np.linspace(0, 2 * np.pi, 65536, endpoint=False)
    e = 0.509
    E = m.copy()
    for _ in range(9):
        E -= (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    nu = np.arctan2(np.sqrt(1 - e * e) * np.sin(E), np.cos(E) - e)
    q = np.exp(2j * nu) / (1 - e * np.cos(E)) ** 3
    a = abs(np.fft.fft(q) / len(m))
    print(
        "m=2 tide, peak harmonic, peak, 79 and 91 fractions",
        np.argmax(a),
        max(a),
        a[N] / max(a),
    )
