"""Artificial shells with relocated or fixed opposite-sector backgrounds."""

import numpy as np
from scipy.ndimage import gaussian_filter1d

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


def transfer(u, v):
    """Align 2022 shell pairs on one flank, predict 2023 on the other.
    Never use the validation flank or 2023 to choose an angle."""
    # Exclude spike and leave a central buffer between fit and prediction.
    flanks = [
        np.flatnonzero((ANGLE >= lo) & (ANGLE <= hi))
        for lo, hi in [(205, 215), (228, 235)]
    ]
    ii, jj = np.where(~np.eye(len(u), dtype=bool))
    steps = np.arange(-15, 16)

    def corr(q, idx):
        a = q[ii][:, None, idx]
        b = q[jj][:, idx[None, :] + steps[:, None]]
        ok = np.isfinite(a + b)
        n = ok.sum(2)

        def center(c):
            t = np.where(ok, c, 0.0)
            return np.where(ok, c - (t.sum(2) / np.maximum(1, n))[:, :, None], 0.0)

        l, r = center(a), center(b)
        d = np.sqrt((l * l).sum(2) * (r * r).sum(2))
        return np.where(
            n >= 0.70 * len(idx), (l * r).sum(2) / np.maximum(1e-15, d), np.nan
        )

    records = []
    for k, ind in enumerate(flanks):
        train = corr(u, ind)
        test = corr(v, flanks[1 - k])
        best = np.where(np.isfinite(train), train, -np.inf).argmax(1)
        i = np.arange(len(best))
        records.append(
            np.c_[train[i, best], test[i, 15], test[i, best], steps[best] * 0.2]
        )
    a = np.vstack(records)
    return a[np.isfinite(a).all(1)]


def artificial(
    z,
    n=128,
    seed=531,
    later=None,
    wander=0.0,
    fractions=(None, 0, 0.25, 0.5, 0.75, 1.0),
    transfer_test=False,
):
    rng = np.random.default_rng(seed)
    img, m, stars = data(z, BANDS[0])
    calibration = [
        (img, m, stars),
        data(later, BANDS[0]) if later is not None else (img, m, stars),
    ]
    trace = path(z)[MAIN]
    brightness = profiles(z, BANDS[0], path(z))[0][MAIN]
    peak = np.nanmax(brightness[:, USE], axis=1)
    rad = RADIUS[:, None]
    nr = len(trace)
    tests = []
    for frac in fractions:
        for trial in range(n):
            # A different generative law from the estimator: knots at random
            # azimuths above a smooth, curved Gaussian arc. Vary shape by shell.
            def lumps(count):
                loc = rng.uniform(207, 234, (count, 7, 1))
                scale = rng.uniform(0.28, 0.85, (count, 7, 1))
                return np.sum(np.exp(-0.5 * ((ANGLE - loc) / scale) ** 2), axis=1)

            amp = 0 if frac is None else 0.25
            common = lumps(1)
            if wander:
                # Retrospective: rigidly turn the same structure by a different
                # Gaussian offset each orbit, kept fixed between visits.
                common = np.array(
                    [
                        np.interp(ANGLE - d, ANGLE, common[0])
                        for d in rng.normal(0, wander, nr)
                    ]
                )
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
                frame, meta, field = calibration[epoch]
                offset = rng.integers(0, 201)
                # In the second run use both independent visits and the actual
                # 2023 roll. Keep the sector in place so sky sources are fixed.
                noise = np.roll(frame[1], offset, axis=1) if later is None else frame[1]
                fake = noise.copy()
                predicted = trace + epoch * 0.371
                offsets = rng.normal(0, 0.03, size=2)
                for k in range(nr):
                    use = abs(RADIUS - predicted[k, 100]) < 2.6
                    delta = rad[use] - predicted[k] - offsets[0]
                    along = ANGLE + np.rad2deg(offsets[1] / predicted[k, 100])
                    source = np.interp(along, ANGLE, flux[k])
                    if transfer_test:
                        # Include the F770W beam in azimuth for the new test.
                        # The Gaussian radial width is the apparent width.
                        sigma = np.degrees(0.269 / 2.35482 / predicted[k, 100])
                        source = gaussian_filter1d(source, sigma / 0.2)
                    fake[use] += np.exp(-0.5 * (delta / width[k]) ** 2) * source
                bright = contrast(fake, predicted)
                ok = masks(predicted, meta, field, 0) & np.isfinite(bright)
                out.append(fine(bright, ok, predicted, 0))
            row = [(-1 if frac is None else frac), *summary(match(*out))]
            if transfer_test:
                row.extend(transfer(*out).mean(0)[:3])
            tests.append(row)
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
