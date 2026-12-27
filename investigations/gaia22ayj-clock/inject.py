"""Cadence-based timing calibration, run before the first target fit."""

import numpy as np
from model import BASE, RATE, Fit, clock, mesh, setup


def inject(s, n=256):
    rng = np.random.default_rng(8431)
    t, dt = s.t, s.dt
    night = np.unique(s.d.night, return_inverse=True)[1]
    season = np.unique(s.d.season, return_inverse=True)[1]
    blue = (s.d.filtercode.to_numpy() == "zg")[:, None]
    out = []
    for label in ["steady", "reported", "moving_spots"]:
        q = RATE if label == "reported" else 0.0
        # Different forward model from the sinusoidal magnitude fit. Two unequal
        # sources in flux density, different widths, colors and viewing phases.
        x = rng.uniform(-0.4, 0.4, n)
        ph = (clock(t[:, None], x, q) + rng.random(n) + 0.018 * blue) % 1
        shift = np.zeros_like(ph)
        ratio = rng.uniform(0.5, 0.9, n) * (1 - 0.18 * blue)
        if label == "moving_spots":
            shift = rng.normal(0, 0.035, (season.max() + 1, n))[season]
            ratio *= rng.uniform(0.55, 1.45, (season.max() + 1, n))[season]
        flux = 1.0
        for c, width, height in [(0.05, 0.089, 5.0), (0.535, 0.107, 5.0 * ratio)]:
            for frac in (np.arange(7) - 3) / 7:
                z = ((ph + frac * dt[:, None] / BASE - c - shift + 0.5) % 1 - 0.5) / width
                flux = flux + height * np.exp(-0.5 * z * z) / 7
        mag = -2.5 * np.log10(flux)
        mag += rng.normal(0, 0.07, (night.max() + 1, n))[night]
        mag += rng.normal(size=mag.shape) * np.hypot(s.d.magerr.to_numpy()[:, None], 0.12)
        out.append(mag)
    return np.column_stack(out)


def calibration(d, n=256):
    s = Fit(d)
    y = inject(s, n)
    x, q = mesh()
    z = s.grid(x, q, y)
    # Compare minima on the same grid. Aggregate counts do not use the true phase.
    rate = q[z.min(axis=0).argmin(axis=0)]
    gain = z[:, q == 0, :].min(axis=(0, 1)) - z[:, q == RATE, :].min(axis=(0, 1))
    counts = []
    for k, label in enumerate(["steady", "reported", "moving_spots"]):
        sl = slice(k * n, (k + 1) * n)
        r, g = rate[sl], gain[sl]
        row = [int(sum(r > 0)), int(sum(g > 0)), int(sum(g > 20))]
        print(
            label,
            row,
            "q",
            np.percentile(r, [5, 50, 95]),
            "gain",
            np.percentile(g, [5, 50, 95]),
            flush=True,
        )
        counts.append(row)
    return counts


if __name__ == "__main__":
    from calibrate import photometry
    from obtain import TARGET

    d = setup(photometry(*next(iter(TARGET.items()))))
    print(len(d), d.event.sum(), flush=True)
    calibration(d[~d.event])
