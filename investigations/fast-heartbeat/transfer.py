"""Alternative aperture sums and actual time-domain injections in old exposures."""

import numpy as np
from calibrate import profiles, ZERO, OLD
from spatial import data, prep, maps, T0, PER, F, response, group, NEAR
from obtain import C


def fit(s):
    t, raw, xy, dt, _ = data(s)
    yy = group(s)
    # Avoid fitting the lower clock at exactly the same frequency in all years.
    f0 = [0.76174, 0.76246, 0.762049, 0.762049][yy]
    f1 = [7.0062, 7.0060, F, F][yy]
    f2 = [1.24893, 1.2491, 1.24940, 1.24940][yy]
    fs = np.r_[F, 14.01223, f1, 2 * f1, 230 / PER, 460 / PER]
    rng = np.random.default_rng(902 + s)
    # An elliptical source different from the search kernel, equal total
    # brightness each year. Two independent phase choices, constant by year.
    alpha = rng.uniform(0, 2 * np.pi)
    model = profiles(xy, ZERO, np.array([alpha]))[0]
    rid = np.linalg.norm(xy, axis=1)
    # Outer background without fitting pointing or the central waveform.
    ok = np.isfinite(raw).all(axis=0) & (np.nanmedian(raw, axis=0) > 1)
    rr = rid[ok]
    aperture = np.column_stack([rr < a for a in (1.2, 2.0, 3.0)]).astype(float)

    def sample(flux):
        t1, a, k = prep(t, flux, xy)
        # Point-source estimate and residual sky from an annulus.
        b = a @ response(xy[k], ZERO).T
        m = np.isin(t, t1)
        z = flux[m][:, ok]
        z = z - np.median(z, axis=0)
        z -= np.median(z[:, (rr > 3.5) & (rr < 5.5)], axis=1, keepdims=True)
        return t1, np.c_[b, z @ aperture]

    short = t - T0
    t1, z = sample(raw)
    slow = maps(t1, z, dt, np.array([f0, f2]), 3.0)
    fast = maps(t1, z, dt, fs, 0.29)
    test = []
    for scale, offset in [(0.5, 0.3), (1.0, 2.4)]:
        m = 0.59 * np.cos(2 * np.pi * F * short + offset) * np.sinc(
            F * dt
        ) + 0.28 * np.sin(2 * np.pi * 14.01223 * short - offset) * np.sinc(
            14.01223 * dt
        )
        tx, zx = sample(raw + 0.90 * scale * m[:, None] * model)
        test.append(maps(tx, zx, dt, fs[:2], 0.29))
    # Check both local peaks and aperture noise using the actual FFI cadence.
    null = maps(t1, z, dt, np.r_[NEAR, 2 * NEAR], 0.29)
    ff = np.linspace(F - 0.008, F + 0.008, 161)
    zoom = maps(t1, z, dt, ff, 0.29)
    return dict(
        slow=slow,
        fast=fast,
        test=np.array(test),
        weight=dt * len(t1),
        zoom=zoom,
        ff=ff,
        null=null,
    )


def read(s):
    dest = C / f"compare-{s}.npz"
    if not dest.exists():
        np.savez_compressed(dest, **fit(s))
    return dict(np.load(dest))


def summary(S):
    a = [read(s) for s in S]

    def combine(k):
        z = np.average([j[k] for j in a], axis=0, weights=[j["weight"] for j in a])
        return np.linalg.norm(z, axis=-2)

    v = combine("zoom")
    return (
        combine("slow"),
        combine("fast"),
        combine("test"),
        v.max(axis=0),
        a[0]["ff"][v.argmax(axis=0)],
    )


if __name__ == "__main__":
    for g in OLD:
        print(g)
        for a in summary(g):
            print(a.round(5))
