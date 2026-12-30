"""Orbital phase in cycles since X-ray eclipse. Slow phase from Chou (2026)."""

from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
TWOPI = 2 * np.pi


def orbit(mjd, cubic=True):
    t0, p, a, b = (
        (53013.5894, 1.40837655, -5.13e-9, -2.5e-13)
        if cubic
        else (53013.58844, 1.40837572, -4.97e-9, 0)
    )
    n = (np.asarray(mjd) - t0) / p
    for _ in range(3):
        n = (np.asarray(mjd) - t0) / p - 0.5 * a * n * n - b * p * n**3 / 6
    return n


def slow(mjd):
    t = np.asarray(mjd) - 50075.472
    ph = TWOPI * t / 8900
    return t / 30.3187 - (
        0.023 + 2.60e-5 * t + 0.044 * np.cos(ph) - 0.00376 * np.sin(ph)
    )


def blind_period(t, f, error, pmin, pmax, n=6000):
    # Explicit harmonic regression after fitting a constant, with grid in frequency.
    t = np.asarray(t)
    freq = np.linspace(1 / pmax, 1 / pmin, n)
    w = np.asarray(error) ** -2
    w = w / w.sum()
    y = f - w @ f
    z = []
    for freqset in np.array_split(freq, 60):
        a = TWOPI * freqset[:, None] * (t - t.mean())
        c, s = np.cos(a), np.sin(a)
        c -= (c @ w)[:, None]
        s -= (s @ w)[:, None]
        cc, cs, ss = (c * c) @ w, (c * s) @ w, (s * s) @ w
        cy, sy = c @ (y * w), s @ (y * w)
        z.extend((ss * cy**2 + cc * sy**2 - 2 * cy * sy * cs) / (cc * ss - cs**2))
    z = np.array(z)
    return 1 / freq[z.argmax()], z.max() / (w @ y**2)


# HEASARC sector calendar. Blocks span start of first sector through end of last.
BLOCKS = [
    (1, 3, 58324, 58408),
    (4, 5, 58410, 58463),
    (7, 9, 58491, 58567),
    (10, 13, 58568, 58681),
    (27, 29, 59035, 59113),
    (30, 32, 59115, 59199),
    (33, 35, 59201, 59279),
    (37, 39, 59306, 59389),
    (61, 63, 59962, 60040),
    (64, 68, 60040, 60181),
    (87, 90, 60662, 60774),
    (93, 95, 60829, 60907),
    (96, 98, 60907, 61045),
]
CAMPAIGN = np.repeat(np.arange(4), [4, 4, 2, 3])


def block(sec):
    return next(k for k, (a, b, _, _) in enumerate(BLOCKS) if a <= sec <= b)


def phase(v):
    return np.angle(v) / TWOPI


def wrap(t):
    return (t + 0.5) % 1 - 0.5


def swift(key="dwell"):
    with np.load(ROOT / "bat.npz") as f:
        t, r, e = f[key].T
    return 58000 + t * 1.0e-6, r * 1.0e-8, e * 1.0e-8


def xray(
    i, key="dwell", pad=15.0, eclipse=0.1, nh=3, offset=0.0, sys=0.003, emin=0.001
):
    t, f, e = swift(key)
    a, b, lo, hi = BLOCKS[i]
    use = (t >= lo - pad) & (t < hi + pad)
    if key == "dwell":
        use &= (abs(wrap(orbit(t))) > eclipse) & (e >= emin)
    t, f, e = t[use] + offset, f[use], np.hypot(e[use], sys)
    p = slow(t)
    cycles = np.floor(p + 0.5)
    X = np.column_stack(
        [np.ones(len(p))]
        + [fun(TWOPI * n * p) for n in range(1, nh + 1) for fun in [np.cos, np.sin]]
    )

    def estimate(keep):
        co = np.linalg.lstsq(X[keep] / e[keep, None], f[keep] / e[keep], rcond=None)[0]
        return co[1] + 1j * co[2]

    z = estimate(np.ones(len(t), bool))
    jack = phase(np.array([estimate(cycles != j) for j in np.unique(cycles)]) / z)
    return phase(z), np.std(jack) * np.sqrt(len(jack) - 1), abs(z), len(t)
