"""Recovery on real rotated skies. Each trial generates two visits."""

import numpy as np
from scipy.ndimage import gaussian_filter
from measure import PA, coords, grid, cut, moments, net, single
from knots import fit


def inject(s, theta, rng, places, ratio, radii, sc):
    im, p, mat, psf = s[0]
    # Integrate flat disks at 5x native resolution. Blur before charge binning.
    sub = 5
    pix = np.sqrt(-np.linalg.det(mat))
    size = im.shape[0]
    y, x = np.indices((size * sub,) * 2)
    X, Y = (
        coords(theta).T
        @ mat
        @ np.stack([(x - 2) / sub - p[0], (y - 2) / sub - p[1]]).reshape(2, -1)
    ).reshape(2, *x.shape)
    d = np.zeros_like(X)
    for loc, r, flux in zip(
        places, radii, np.array([1, ratio]) * 8.5 * sc / (1 + ratio)
    ):
        m = (X - loc) ** 2 + (Y - rng.normal(0, 0.008)) ** 2 < r**2
        d[m] += flux / m.sum()
    # Vary FWHM ~62-90 mas. Include diffuse skirt.
    sig = rng.uniform(0.026, 0.038) * sub / pix
    lum = 0.9 * gaussian_filter(d, sig) + 0.1 * gaussian_filter(d, sig * 2)
    # Diffuse, slowly bending stream already at instrumental resolution
    w = 0.045 + np.clip(X - 0.4, -0.2, 0.3) * rng.uniform(0.03, 0.075)
    jet = (
        380
        * sc
        * np.clip(1 - rng.uniform(0.7, 1.6) * (X - 0.4), 0.1, 2)
        * np.exp(-0.5 * ((Y - 0.016 - 0.05 * (X - 0.4)) / w) ** 2)
    )
    lum += jet * (X > 0) * (pix / sub) ** 2
    plus = lum.reshape(size, sub, size, sub).sum((1, 3))
    pp = p + rng.normal(0, 0.003, 2) / pix
    return [(im + plus, pp, mat, psf)]


def trial(stamp, pa):
    x = grid((0.25, 0.60), 0.025)
    y = grid((-0.15, 0.15), 0.025)
    X, Y = np.meshgrid(x, y)
    z = cut(stamp, x, y, pa)
    a, b, c, _ = fit(X, Y, z)
    a1, b1, c1, _ = fit(X, Y, z, 1)
    # Descriptive residual gain in nominal PSF-sized areas
    gain = (c1**2 / c**2 - 1) * 0.35 * 0.30 / 0.085**2
    return np.r_[
        a[:, 0],
        np.diff(a[:, 0]),
        gain,
        a1[0, 0],
        moments(stamp, pa)[1:3],
        net(stamp, pa)[1],
    ]


def calibration(d, n=96):
    rng = np.random.default_rng(330264)
    cases = {}
    for status in ["fixed", "moving"]:
        rows = []
        for i in range(n):
            band = "ubi"[i % 3]
            sc = dict(u=0.48, b=1.0, i=1.36)[band]
            theta = PA + np.deg2rad(rng.uniform(63, 117))
            r = rng.uniform(0.039, 0.070, 2)
            rows.append(
                [
                    trial(
                        inject(
                            d[year + band],
                            theta,
                            rng,
                            loc,
                            np.exp(rng.uniform(-0.7, 0.7)),
                            r,
                            sc,
                        ),
                        theta,
                    )
                    for year, loc in [
                        ("15", [0.359, 0.478]),
                        (
                            "19",
                            [0.416, 0.493] if status == "moving" else [0.359, 0.478],
                        ),
                    ]
                ]
            )
        cases[status] = np.array(rows)
        t = cases[status]
        diff = t[:, 1] - t[:, 0]
        print(
            status,
            "median change, RMS about median",
            np.median(diff, 0).round(2),
            np.std(diff, 0).round(2),
        )
        print(
            "both knots within 20 mas",
            np.sum(
                np.max(
                    np.abs(
                        t[:, 1, :2] - ([416, 493] if status == "moving" else [359, 478])
                    ),
                    axis=1,
                )
                <= 20
            ),
            "of",
            n,
            "pair narrows by >=30 mas",
            sum(diff[:, 2] <= -30),
            "center advances >=20 mas",
            sum(diff[:, 4] >= 20),
            "both",
            sum((diff[:, 2] <= -30) & (diff[:, 4] >= 20)),
        )
        print(
            "relative net flux change 16/50/84",
            np.percentile(t[:, 1, -1] / t[:, 0, -1] - 1, [16, 50, 84]).round(4),
        )
    return cases
