"""Artificial shells in the real opposite sector before second-epoch access."""

import numpy as np

from patterns import (
    ANGLE,
    BANDS,
    MAIN,
    RADIUS,
    USE,
    contrast,
    data,
    fine,
    masks,
    match,
    path,
    profiles,
    summary,
)


def artificial(z, n=128, seed=531):
    rng = np.random.default_rng(seed)
    img, m, stars = data(z, BANDS[0])
    trace = path(z)[MAIN]
    brightness = profiles(z, BANDS[0], path(z))[0][MAIN]
    peak = np.nanmax(brightness[:, USE], axis=1)
    rad = RADIUS[:, None]
    nr = len(trace)
    tests = []
    for frac in [None, 0, 0.25, 0.5, 0.75, 1.0]:
        for trial in range(n):
            # A different generative law from the estimator: knots at random
            # azimuths above a smooth, curved Gaussian arc. Vary shape by shell.
            def lumps(count):
                loc = rng.uniform(207, 234, (count, 7, 1))
                scale = rng.uniform(0.28, 0.85, (count, 7, 1))
                return np.sum(np.exp(-0.5 * ((ANGLE - loc) / scale) ** 2), axis=1)

            amp = 0 if frac is None else 0.25
            common = lumps(1)
            f = frac or 0
            wave = amp * (np.sqrt(f) * common + np.sqrt(1 - f) * lumps(nr))
            cen = rng.uniform(219, 222, (nr, 1))
            scale = rng.uniform(5.2, 7.3, (nr, 1))
            env = np.exp(-0.5 * ((ANGLE - cen) / scale) ** 2)
            flux = peak[:, None] * env * (1 + wave)
            width = rng.uniform(0.21, 0.33, (nr, 1))
            out = []
            for epoch in [0, 1]:
                # Independently relocate the observed background sector.
                noise = np.roll(img[1], rng.integers(0, 201), axis=1)
                fake = noise.copy()
                predicted = trace + epoch * 0.371
                offsets = rng.normal(0, 0.03, size=2)
                for k in range(nr):
                    use = abs(RADIUS - predicted[k, 100]) < 2.6
                    delta = rad[use] - predicted[k] - offsets[0]
                    along = ANGLE + np.rad2deg(offsets[1] / predicted[k, 100])
                    source = np.interp(along, ANGLE, flux[k])
                    fake[use] += np.exp(-0.5 * (delta / width[k]) ** 2) * source
                bright = contrast(fake, predicted)
                ok = masks(predicted, m, stars, 0) & np.isfinite(bright)
                out.append(fine(bright, ok, predicted, 0))
            tests.append([(-1 if frac is None else frac), *summary(match(*out))])
    return np.array(tests)


def describe(a):
    for f in np.unique(a[:, 0]):
        v = a[a[:, 0] == f, 1:]
        print(
            f,
            "same, different, gap, matches",
            np.percentile(v, [16, 50, 84], axis=0).round(3).tolist(),
            flush=True,
        )


if __name__ == "__main__":
    with np.load("2022.npz") as z:
        describe(artificial(z))
