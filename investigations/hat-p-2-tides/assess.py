"""Matched stars, injected Hubble signals and block uncertainty on the optical test."""

import numpy as np
from scipy.stats import f as fisher
from scipy.stats import t as student

from obtain import REF, SECTORS, read
from waves import (
    AMPLITUDE,
    HST,
    SHIFT,
    T0,
    Design,
    F,
    P,
    basis,
    blank,
    projection,
    size,
)


def controls(data, repeats=128):
    """Randomize the orbital zero, carrying the transit mask with the injected pair.
    Fit both quadratures at both frequencies. Fixed-time masks do not depend on flux.
    """
    rng = np.random.default_rng(39903405)
    false = []
    scores = []
    for tic in REF:
        curves = read(data, tic, SECTORS)
        exact = np.array([Design(v).solve() for v in curves.values()])
        false.append(exact)
        counts = []
        for j in range(repeats):
            shift = rng.uniform(-P / 2, P / 2)
            coef = []
            for t, y in curves.values():
                # Keep actual gaps and instrument noise. Slowly varying planetary
                # phase light and broad tidal distortion are absent in the zero-wave model fit.
                phase = (t - T0 - shift) / P
                back = (
                    y + 60 * np.cos(2 * np.pi * phase) + 90 * np.cos(4 * np.pi * phase)
                )
                d = Design((t, back), epoch=T0 + shift)
                t = d.t - shift
                a = 2 * np.pi * (t[:, None] - T0) * F
                # Independently sample 11 sub-exposures, rather than reusing the fitted basis.
                lag = np.arange(-5, 6) / 11 * 120 / 86400

                model = np.cos(a + 2 * np.pi * F * SHIFT) @ (
                    AMPLITUDE * np.mean(np.cos(2 * np.pi * lag[:, None] * F), axis=0)
                )
                x = d.project(basis(t))
                coef.append(
                    np.linalg.lstsq(
                        x, np.column_stack((d.y, d.project(model))), rcond=None
                    )[0].T
                )
            avg = np.mean(coef, axis=0)
            null, signal = avg
            np.testing.assert_allclose(signal, HST, atol=0.001)
            counts.append([null + scale * signal for scale in [0.0, 0.5, 1.0]])
        scores.append(counts)
    return np.array(false), np.array(scores)


def summary_controls(false, tests):
    d = tests.reshape(-1, 3, 4)
    # Require both modes to clear the 95th percentile of the LARGER spurious amplitude.
    r = np.percentile(size(d[:, 0]).max(axis=1), 95)
    hit = (size(d).min(axis=2) > r).sum(axis=0)
    print("Comparison stars, mean coefficients, amplitudes and projection")
    for tic, v in zip(REF, false, strict=True):
        z = v.mean(0)
        print(tic, z.round(2), size(z).round(2), round(projection(z), 3))
    print("Threshold, 0 / half / full passes", r, hit, len(d))
    print(
        "Template scales at 2.5, 50, 97.5 percentiles",
        np.percentile(projection(d), [2.5, 50, 97.5], axis=0),
    )
    return r, hit


def scores(curves, f=F, nearby_mean=None):
    offs, _ = blank()
    raw = []
    nearby = []
    deleted = []
    lengths = []
    for j, (s, (t, y)) in enumerate(curves.items()):
        model = Design((t, y))
        raw.append(model.solve(f))
        lengths.append(len(model.t))
        if nearby_mean is None:
            nearby.append(model.scan(offs))
            assert np.max(abs(nearby[-1][0] - model.solve(F + offs[0]))) < 1e-5
        for cycle in np.unique(np.rint((model.t - T0) / P)):
            omit = Design((t, y), omit=cycle)
            deleted.append((j, cycle, omit.solve(f)))
    # A planetary orbit may span a sector boundary. Omit its entire contribution.
    v = np.array(raw)
    ids = np.unique([r[1] for r in deleted])
    jack = np.tile(v, (len(ids), 1, 1))
    for j, k, s in deleted:
        jack[np.searchsorted(ids, k), j] = s
    if nearby_mean is None:
        nearby_mean = np.array(nearby).mean(0)
    return v, nearby_mean, jack.mean(1), lengths


def pooled(v, blanks, jack):
    """Uncertainty scales and conservative upper radii. No independent-bin assumption."""
    n = len(v)
    clean = blanks[blank()[1]]
    avg = v.mean(0)

    # Quadrature, phase-projected and paired-template noise scales.
    def vector(a):
        return np.column_stack((a, projection(a)))

    replicates = [
        (vector(v) - vector(v).mean(0)) / np.sqrt(n * (n - 1)),
        (vector(jack) - vector(jack).mean(0)) * np.sqrt((len(jack) - 1) / len(jack)),
        vector(clean) / np.sqrt(len(clean) - 1),
        vector(blanks) / np.sqrt(len(blanks) - 1),
    ]
    cov = np.array([q.T @ q for q in replicates])
    errors = np.sqrt(cov.diagonal(axis1=1, axis2=2))
    se = errors.max(0)
    # 95% simultaneous upper limits via two 97.5% confidence disks.
    # Enclose Hotelling ellipses in disks. At least six sectors are preferred.
    norm = fisher.ppf(0.975, 2, n - 2) * 2 * (n - 1) / (n - 2) if n > 2 else np.nan
    var = np.array(
        [np.linalg.eigvalsh(cov[:, k : k + 2, k : k + 2])[:, -1] for k in (0, 2)]
    )
    radii = np.stack(
        (
            np.sqrt(norm * var[:, 0]),
            np.sqrt(
                2
                * fisher.ppf(0.975, 2, len(jack) - 2)
                * (len(jack) - 1)
                / (len(jack) - 2)
                * var[:, 1]
            ),
            np.percentile(size(clean), 97.5, axis=0),
            np.percentile(size(blanks), 97.5, axis=0),
        )
    )
    # Projection is one pre-specified scalar. Include local upper noise tails.
    pad = max(
        student.ppf(0.975, n - 1) * se[4],
        np.percentile(abs(projection(clean)), 95),
        np.percentile(abs(projection(blanks)), 95),
    )
    return {
        "v": avg,
        "amplitude": size(avg),
        "scale": projection(avg),
        "errors": errors,
        "sigma": se,
        "scale_pad": pad,
        "radii": radii,
        "limits": size(avg) + np.nanmax(radii, axis=0),
        "rank": np.sum(size(clean) >= size(avg), axis=0),
        "denom": len(clean),
        "n_delete": len(jack),
    }


def report(curves):
    v, b, j, m = scores(curves)
    for s, w, k in zip(curves, v, m, strict=True):
        print("sector", s, k, w.round(2), size(w).round(2), round(projection(w), 3))
    r = pooled(v, b, j)
    for key, value in r.items():
        print(key, np.round(value, 4))
    return r
