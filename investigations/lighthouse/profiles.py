"""Measure cross-filament profiles with a common spatial and detector mask."""

from reduce import *
from scipy.ndimage import gaussian_filter1d as smooth
from scipy.signal import fftconvolve

Y = v[:-1] + 0.5
STARS = [(253, -23, 6), (270, -37, 5), (285, -76, 8), (308, -34, 6)]


def strip(count, time, rad=1.0, energy=None):
    x = u[:-1, None] + 0.5
    keep = np.ones(time.shape, bool)
    for i, j, k in STARS:
        keep &= (x - i) ** 2 + (Y - j) ** 2 > (rad * k) ** 2
    take = count.sum(axis=-1) if energy is None else count[:, :, energy]

    def collapse(a):
        return (a * keep)[90:300].reshape(7, 30, -1).sum(axis=1)

    n = collapse(take)
    e = collapse(time) / (time.max() * 30)
    return n, e


def brightness(n, e):
    z = n / np.maximum(0.12, e)
    bg = abs(Y) > 60
    base = n[..., bg].sum(axis=-1) / e[..., bg].sum(axis=-1)
    return np.where(e > 0.12, z - base[..., None], 0.0)


def apex(n, e, width=4, extent=45):
    f = smooth(brightness(n, e), width, axis=-1)
    i = np.argmax(np.where(abs(Y) < extent, f, -np.inf), axis=-1)
    return Y[i] + peak(f, i)


def peak(a, i):
    def at(j):
        return np.take_along_axis(a, (i + j)[..., None], axis=-1)[..., 0]

    l, m, r = at(-1), at(0), at(1)
    return np.clip(0.5 * (r - l) / np.maximum(2 * m - l - r, 1e-10), -0.5, 0.5)


def ridge(n, e, seed=1701, N=512):
    y = apex(n, e)
    draw = np.random.default_rng(seed).poisson(n, size=(N, *n.shape))
    reps = apex(draw, e)
    return y, reps.std(axis=0)


def offset(a, b, width=2.5, extent=45):
    # Correlate the two independent, background-removed transverse excesses.
    left = smooth(a, width, axis=-1) * (np.abs(Y) < extent)
    right = smooth(b, width, axis=-1)
    curve = fftconvolve(right, left[..., ::-1], axes=-1)
    lag = np.arange(-len(Y) + 1, len(Y))
    i = np.argmax(np.where(abs(lag) <= 42, curve, -np.inf), axis=-1)
    return lag[i] + peak(curve, i)


def measure(n, e, seed=2601, N=512, width=2.5, extent=45):
    a, b = brightness(n, e)
    obs = offset(a, b, width, extent)
    rng = np.random.default_rng(seed)
    r = rng.poisson(n[:, None], size=(2, N, *n.shape[1:]))
    x, y = brightness(r, e[:, None])
    trial = offset(x, y, width, extent)
    return obs, trial.std(axis=0)
