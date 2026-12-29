"""Stress the translation solver with another camera's view of the same jet."""

import numpy as np
from scipy.ndimage import gaussian_filter, shift

from profiles import BOX, SCALE, Compare

# Comparison-template speeds in mas per Julian year. Whole E uses both published peaks.
RATES = {
    "D": [0, 1.1],
    "E": [-4.4, 0, 7.2, 9.6],
    "F": [0, 1.4, 7.0],
    "DE": [0, 1.1],
    "DM": [0, 16.2],
    "DW": [0, 5.7, 8.5],
    "EE": [-4.4, 0, 9.6],
    "EW": [-4.4, 0, 7.2],
    "FE": [0, 7.0],
    "FM": [0, 1.4],
    "I": [0, -0.9],
    "local": [0],
}


def test(template, camera, n=48, seed=87632, stationary=False):
    rng = np.random.default_rng(seed)
    keys = ["DW"] if stationary else BOX
    fits = {k: Compare(template, camera, k) for k in keys}
    shifts = [0] if stationary else [0, 0.08, -0.08]
    arr = np.empty((n, len(shifts), len(keys)))
    for i in range(n):
        # Independent realization of noise, PSF and contrast relative to ACS.
        z = rng.normal(size=camera.shape)
        z = gaussian_filter(z, rng.uniform(0.09, 0.20) / SCALE)
        weight = np.exp(np.clip(0.32 * z / z.std(), -0.8, 0.8))
        dy, dx = rng.normal(0, 0.006, 2)
        image = gaussian_filter(camera * weight, rng.uniform(0.0, 0.026) / SCALE)
        for j, x in enumerate(shifts):
            fake = shift(image, [dy / SCALE, (dx + x) / SCALE], order=3)
            for l, m in enumerate(fits.values()):
                m.set_target(fake)
                arr[i, j, l] = m.fit()[0] * 1000
    return arr


def floors(arr):
    return np.maximum(10, np.sqrt((arr[:, 0, :] ** 2).mean(axis=0)))


def summary(arr):
    scale = floors(arr)
    for j, k in enumerate(BOX):
        t = arr[:, :, j]
        print(
            k,
            *(
                np.round(
                    [scale[j], np.percentile(abs(t[:, 0]), 95), *np.median(t, axis=0)],
                    1,
                )
            ),
            (abs(t[:, 0]) >= 3 * scale[j]).sum(),
            (t[:, 1] >= 3 * scale[j]).sum(),
            (t[:, 2] <= -3 * scale[j]).sum(),
        )


def forecast(template, target, k, years):
    """Fixed axial forecasts in RATES order. 0 means identical up to intensity and pedestal."""
    model = Compare(template, target, k)
    return np.array([model.score(r * years * 0.001) for r in RATES[k]])
