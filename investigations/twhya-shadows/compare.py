"""Historical control, harmonic directions and aligned full-circle comparisons."""

import numpy as np

from measure import by_roll, combine, profiles
from stis import PA, median, wrap

EPOCHS = ["may15", "mar16", "jun", "dec", "mar23", "mar24"]


def stacks(obs, rho, **kwargs):
    a = profiles(obs, rho, **kwargs)
    if len(a) == 12:
        # The three dithers are ordered by dither and then by orientation.
        return np.vstack([a[:3], median(a[3:].reshape(3, 3, -1), 0)])
    return a


def harmonic(a):
    good = np.isfinite(a)
    phi = np.deg2rad(PA[good])
    mat = np.column_stack([np.ones(len(phi)), np.cos(phi), np.sin(phi)])
    f, x, y = np.linalg.lstsq(mat, a[good], rcond=None)[0]
    return np.array([np.rad2deg(np.arctan2(y, x)) % 360, np.hypot(x, y) / f])


def agreement(x, y, exclude=False):
    assert np.isfinite(y).all()
    ok = np.isfinite(x)
    if exclude:
        ok &= (PA < 210) | (PA > 270)
    corr = np.array([np.corrcoef(x[ok], np.roll(y, k)[ok])[0, 1] for k in range(72)])
    return np.r_[corr[0], sum(corr >= corr[0]), corr.max(), wrap(5 * np.argmax(corr))]


def variants(rows, rho):
    p = stacks(rows, rho)
    a = [combine(p), *by_roll(p), *(combine(v) for v in np.split(p, 2))]
    if len(p) == 6:
        raw = profiles(rows, rho)
        a += [combine(np.vstack([raw[:3], q])) for q in np.split(raw[3:], 3)]
    a += [
        combine(stacks(rows, rho, **opt))
        for opt in (
            [{"dk": k} for k in [-0.07, 0.07]]
            + [{"shift": s} for s in [(-0.15, 0), (0.15, 0), (0, -0.15), (0, 0.15)]]
            + [{"margin": 1.5}]
        )
    ]
    return np.array(a)


def directions(rows, rho=88):
    a = np.array([harmonic(v) for v in variants(rows, rho)])
    pa = a[0, 0]
    shifts = wrap(a[:, 0] - pa)
    return np.r_[a[0], pa + shifts.min(), pa + shifts.max()]


def vector_models(t, h):
    # Fit both real quadratures of the first harmonic. Equal weight per date.
    # The last date's prediction is retrospective, not an unopened observation.
    z = h[:, 1] * np.exp(1j * np.deg2rad(h[:, 0]))
    advance = np.exp(1j * np.deg2rad(22.7 * (t - t[1]) / 365.25))
    mat = np.column_stack((np.ones(len(t)), advance))
    tests = []
    for design in (mat[:, :1], mat[:, 1:], mat):
        fit = design @ np.linalg.lstsq(design, z, rcond=None)[0]
        prediction = design[-1] @ np.linalg.lstsq(design[:-1], z[:-1], rcond=None)[0]
        tests.append(
            [
                np.sqrt(np.mean(abs(z - fit) ** 2)),
                np.angle(prediction, deg=True) % 360,
                abs(prediction),
                abs(z[-1] - prediction),
            ]
        )
    return np.array(tests)


def higher(a):
    """Remove the mean and both first-harmonic quadratures on a full annulus."""
    assert np.isfinite(a).all()
    x = np.deg2rad(PA)
    b = np.column_stack([np.ones(len(x)), np.sin(x), np.cos(x)])
    return a - b @ np.linalg.lstsq(b, a, rcond=None)[0]


def scattering(g=0.6, inclination=8.74, height=0.15, near=245):
    """A favorable fixed near side. Single scattering with no occultation."""
    i = np.deg2rad(inclination)
    mu = (height * np.cos(i) + np.sin(i) * np.cos(np.deg2rad(PA - near))) / np.hypot(
        1, height
    )
    y = (1 + g * g - 2 * g * mu) ** -1.5
    return y / y.mean()


def roll_wave(a, b, pa, other, bar, rho=88):
    """Fit the difference of the same sky wave at two detector orientations."""
    from stis import fit, profile, residual

    pos = fit(a, b)
    diff = residual(a, b, pos, bar=bar, strict=True)
    v = profile(diff, pos, pa, rho)
    ok = np.isfinite(v)
    x = np.deg2rad(PA[ok])
    y = x + np.deg2rad(other - pa)
    X = np.c_[np.ones(len(x)), np.cos(x) - np.cos(y), np.sin(x) - np.sin(y)]
    c = np.linalg.lstsq(X, v[ok], rcond=None)[0]
    return np.array(
        [
            np.rad2deg(np.arctan2(c[2], c[1])) % 360,
            np.hypot(*c[1:]),
            ok.sum(),
            np.std(v[ok]),
            np.std(v[ok] - X @ c),
        ]
    )


def roll_control(a, b, template):
    """Place the 2016 pattern, with and without half a turn, onto disjoint PSF frames."""
    from itertools import permutations

    from stis import X, Y, peak_center

    def inject(row, index, turn):
        im = row["stars"][index] * row["fit"][4]
        if turn is None:
            return im
        x, y = peak_center(im)
        r = np.hypot(X - x, Y - y)
        theta = row["pa"] + np.degrees(np.arctan2(x - X, Y - y)) - turn
        # Round observed 2024 count scale times r^2. Use a soft taper off the annulus.
        src = 420 * np.interp(theta, PA, template, period=360) / np.maximum(r, 10) ** 2
        return im + src * np.clip((r - 12) / 6, 0, 1) * np.clip((82 - r) / 8, 0, 1)

    values = []
    for turn in [None, 0, 180]:
        results = []
        for i, j in permutations(range(len(a["stars"])), 2):
            x, y = inject(a, i, turn), inject(b, j, turn)
            results.append(roll_wave(x, y, a["pa"], b["pa"], a["bar"]))
        values.append(results)
    return np.array(values)


def forecast(prof, days, rate=22.7, g=0.6, height=0.15, inclination=5.8, near=241.0):
    """Keep azimuthal scattering fixed and rotate the illumination pattern."""
    from motion import rotate

    fixed = scattering(g, inclination, height, near)
    moved = rotate(prof / fixed, rate * days / 365.25) * fixed
    return moved / moved.mean()


def transport(profs, days):
    """Move the June 2021 illumination only, preserving an angular scattering law."""
    from itertools import product

    from measure import metric

    src = profs[np.isfinite(profs).all(axis=1)]
    tests = []
    # Gas geometry and its near/far ambiguity, scattered-light ellipse and opposite
    # side, then a deliberately favorable high inclination toward the southwest.
    for inc, near in [
        (5.8, 241.0),
        (5.8, 61.0),
        (8.74, 165.62),
        (8.74, 345.62),
        (9.77, 241.0),
    ]:
        for g, h, rate in product(
            [0.0, 0.3, 0.6, 0.9], [0.05, 0.15, 0.25], [22.3, 22.7, 23.1]
        ):
            for i, row in enumerate(src):
                val = metric(forecast(row, days, rate, g, h, inc, near))
                tests.append([inc, near, g, h, rate, i, val[2], val[3]])
    return np.array(tests)
