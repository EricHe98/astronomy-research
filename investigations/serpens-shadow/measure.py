"""Fit opposing shadow troughs without imposing either movement or a sign."""

import warnings

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import least_squares

R = np.arange(6.5, 18.0, 1.0)
A = np.arange(-35, 35.1, 0.5)
AXIS = np.array([50.0, 230.0])


def images():
    with np.load("shadow.npz") as hd:
        return {
            k: np.where(v == -32768, np.nan, np.sinh(v / 1800)) for k, v in hd.items()
        }


def center(a):
    y, x = (np.indices(a.shape) - 180) * 0.12
    e = -x
    r = np.hypot(x, y)
    ann = a[(r > 1.35) & (r < 1.8)]
    base = np.nanmedian(ann)
    # Light centroid within a small radius, clipped at the 90th percentile
    # to reduce the leverage of spikes and pixel sampling.
    w = np.maximum(np.minimum(a, np.nanpercentile(a[r < 0.8], 90)) - base, 0)
    w = np.where((r < 0.85) & np.isfinite(w), w, 0)
    if w.sum() == 0:
        return np.array([np.nan, np.nan])
    return np.array([np.average(v, weights=w) for v in (e, y)])


def cuts(image, origin=None, axes=AXIS):
    if origin is None:
        origin = center(image)
    # Smooth to a common scale, mask bright point sources outside the central star.
    finite = np.isfinite(image)
    img = np.nan_to_num(image)

    def smooth(s):
        m = gaussian_filter(finite.astype(float), s)
        return gaussian_filter(img, s) / np.where(m > 0.94, m, np.nan)

    z = smooth(1)
    z[(img > 5 * smooth(6)) | (img > 12)] = np.nan
    y, x = (np.indices(img.shape) - 180) * 0.12
    z[np.hypot(-x - 7.9, y - 3.9) < 1.65] = np.nan
    phi = np.deg2rad(np.array(axes)[:, None, None, None] + A)
    rad = R[:, None, None] + np.arange(-0.45, 0.46, 0.1)[:, None]
    p = 180 + (origin[1] + rad * np.cos(phi)) / 0.12
    q = 180 - (origin[0] + rad * np.sin(phi)) / 0.12
    vals = map_coordinates(z, [p, q], order=1, cval=np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.where(
            np.isfinite(vals).sum(axis=-2) >= 5, np.nanmedian(vals, axis=-2), np.nan
        )


def dip(z, limit=35, edge=5):
    good = np.isfinite(z) & (abs(A) <= limit)
    if good.sum() < 0.7 * np.sum(abs(A) <= limit):
        return np.full(4, np.nan)
    y = z[good]
    t = A[good]
    left = t < (-limit + edge)
    right = t > (limit - edge)
    if min(left.sum(), right.sum()) < 3:
        return np.full(4, np.nan)
    # Interpolate the two measured shoulder levels. A free slope fit inside
    # the dip can put the entire continuum on one side of the shadow.
    gradient = (np.median(y[right]) - np.median(y[left])) / (
        np.median(t[right]) - np.median(t[left])
    )
    continuum = np.median(y[left]) + gradient * (t - np.median(t[left]))
    if min(continuum) <= 0:
        return np.full(4, np.nan)
    y = y / continuum

    def model(x):
        pos, s, d = x
        return 1 - d * np.exp(-0.5 * ((t - pos) / s) ** 2)

    fit = least_squares(
        lambda x: model(x) - y,
        [0, 11, 0.65],
        loss="soft_l1",
        f_scale=0.05,
        bounds=([-22, 2, 0.02], [22, 28, 1.5]),
        max_nfev=180,
    )
    if not fit.success:
        return np.full(4, np.nan)
    p, w, d = fit.x
    return np.array([p, d, w, np.median(abs(fit.fun))])


def fits(profiles, limit=35, edge=5):
    return np.array([[dip(z, limit, edge) for z in wing] for wing in profiles])


def accepted(t):
    pos, amp, w, mad = np.moveaxis(t, -1, 0)
    return (abs(pos) < 21.9) & (amp >= 0.12) & (w > 2.1) & (w < 27.9) & (amp >= 3 * mad)


def changes(f, g):
    a = np.where(accepted(f) & accepted(g), g[..., 0] - f[..., 0], np.nan)[:, -6:]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.where(np.isfinite(a).sum(1) >= 4, np.nanmedian(a, axis=1), np.nan)


def compare(a, b, limit=35, edge=5, jitter=(0.0, 0.0)):
    p = cuts(a)
    q = cuts(b, center(b) + np.array(jitter))
    f, g = [fits(d, limit, edge) for d in (p, q)]
    return changes(f, g), f, g


def angles(x):
    e, w = x
    return np.array([e, w, e - w, (e + w) / 2])


def diagnostic(m, t1, t2):
    a, b = m[t1], m[t2]
    val, f, g = compare(a, b)
    print(t1, t2, "centers", center(a), center(b))
    for v in [f, g]:
        print("Angles", v[:, :, 0].round(2), "accepted", accepted(v).astype(int))
        print("outer depth", np.round(v[:, 6:, 1], 2))
    print("E W E-W average", angles(val).round(3))
    for opts in [
        {"limit": 30},
        {"edge": 8},
        {"edge": 3},
        *[{"jitter": shift} for shift in ((0, 0.1), (0, -0.1), (0.1, 0), (-0.1, 0))],
    ]:
        print(opts, angles(compare(a, b, **opts)[0]).round(3))


def injections(m):
    # Same cloud, same time, two Hubble filters. The measured F125W/F164N
    # color variations perturb non-Gaussian injected shadows. Rotated patches
    # heavily overlap. These are sensitivity checks, not independent p-values.
    rng = np.random.default_rng(18572)
    out = []
    for j in range(24):
        ang = np.array([j * 7.5, j * 7.5 + 180])
        p, q = [cuts(m[k], axes=ang)[:, 6:] for k in ("h18", "color")]
        # Keep even the portions of the cloud with complications. Measure
        # recovery on their *actual* angular color distortion.
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            ratio = q / p
            ratio /= np.nanmedian(ratio, axis=-1, keepdims=True)
        pos = rng.uniform(-10, 1, (2, 1, 1))
        center_sky = rng.uniform(-0.09, 0.09, (2, 1, 1))
        depth = rng.uniform(0.48, 0.78, (2, 1, 1))
        width = rng.uniform(8.5, 11, (2, 1, 1))
        slope = rng.uniform(-0.35, 0.35, (2, 1, 1))

        def stamp(d):
            u = A - pos - d
            flux = (1 + slope * A / 35) * (
                1 - depth + depth * np.exp(-2.2 * np.exp(-0.5 * (u / width) ** 2))
            )
            return flux * np.ones_like(p)

        ini = fits(stamp(0))
        for step in (0, -4, 4):
            end = fits(stamp(step + np.degrees(center_sky / R[None, 6:, None])) * ratio)
            out.append([j, step, *changes(ini, end)])
    return np.array(out)
