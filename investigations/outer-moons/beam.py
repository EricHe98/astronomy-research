"""Independent test of the external orbit on 2017 ALMA images."""

import numpy as np
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares

from motion import ORB, refine, relative


def map_test(n, table):
    k = str(n)
    with np.load("sky.npz") as f:
        image = f[k] / 1000
        pix, major, minor, pa = f[k + "_beam"]
        t = f[k + "_epochs"]
    phase = refine(table, n)[0]
    expected = relative(t[:, 0], t[:, 1:], ORB[n], phase)
    phi = np.deg2rad(pa)
    j, i = np.indices(image.shape) - len(image) // 2
    x, y = -pix * i, pix * j
    radius = np.hypot(x, y)
    inner = radius < 250
    outer = (radius >= 300) & (radius < 680)
    noise = np.std(image[outer])

    def model(X, Y, f, E, N, extra=0):
        e, north = X - E, Y - N
        u = e * np.sin(phi) + north * np.cos(phi)
        v = e * np.cos(phi) - north * np.sin(phi)
        return f * np.exp(
            -4
            * np.log(2)
            * (u * u / (major**2 + extra**2) + v * v / (minor**2 + extra**2))
        )

    # Locate secondary independently within a broad annulus after fitting the core.
    core = radius < 87
    p = least_squares(
        lambda a: model(x[core], y[core], *a) - image[core], [image.max(), 0, 0, 20]
    )
    assert p.success
    resid = image - model(x, y, *p.x)
    pick = np.unravel_index(
        np.argmax(np.where((radius > 90) & (radius < 215), resid, -np.inf)), image.shape
    )

    def cost(a):
        return (
            model(x[inner], y[inner], *a[:4])
            + model(x[inner], y[inner], *a[4:])
            - image[inner]
        )

    pair = least_squares(cost, [*p.x, resid[pick], x[pick], y[pick]])
    assert pair.success
    v = pair.x
    shift = v[5:7] - v[1:3]
    pred = expected + v[1:3]
    forced = map_coordinates(
        resid, np.vstack([pred[:, 1], -pred[:, 0]]) / pix + len(image) // 2, order=1
    )
    return {
        "image": image,
        "pixel": pix,
        "beam": (major, minor, pa),
        "noise": noise,
        "primary": v[:4],
        "secondary": v[4:],
        "shift": shift,
        "expected": expected,
        "forced": forced,
        "peak_snr": v[4] / noise,
        "outer_max": max(resid[outer]) / noise,
        "delta": np.linalg.norm(expected - shift, axis=1),
    }
