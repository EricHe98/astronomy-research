"""TESS optical test of two fixed Hubble frequencies. Time in BTJD, flux in ppm."""

import numpy as np

P = 5.63346961
T0 = 2204.11219
N = np.array([79, 91])
F = N / P
AMPLITUDE = np.array([23.0, 29.0])
SHIFT = np.array([0.99, 1.15]) / 24
CADENCE = 120 / 86400


def pair(amp=AMPLITUDE, shift=SHIFT):
    phi = 2 * np.pi * F * shift
    return np.stack([amp * np.cos(phi), -amp * np.sin(phi)], axis=-1).reshape(
        *phi.shape[:-1], 4
    )


HST = pair()


def basis(t, f=F, dt=CADENCE):
    a = 2 * np.pi * (t[:, None] - T0) * f
    return (
        np.stack([np.cos(a), np.sin(a)], axis=2) * np.sinc(f * dt)[None, :, None]
    ).reshape(len(t), -1)


def predict(t):
    # Independent check of sign convention in Jacobs et al. equation 5.
    return np.sum(
        AMPLITUDE
        * np.cos(2 * np.pi * F * (t[:, None] - T0 + SHIFT))
        * np.sinc(F * CADENCE),
        axis=1,
    )


def size(v):
    return np.hypot(v[..., ::2], v[..., 1::2])


def projection(v):
    return (v @ HST) / (HST @ HST)


def masked(t, epoch=T0, p=P, primary=0.17, secondary=0.20):
    def distance(d):
        return abs((t - epoch - d + p / 2) % p - p / 2)

    return (distance(0) > primary) & (distance(1.09721) > secondary)


class Design:
    """Partial out trends from the data *and* both sinusoids on identical rows."""

    def __init__(
        self,
        curve,
        block=1.0,
        degree=3,
        primary=0.17,
        secondary=0.20,
        omit=None,
        origin=0.0,
        clip=False,
        epoch=T0,
    ):
        t, y = curve
        good = masked(
            t, epoch=epoch, primary=primary, secondary=secondary
        ) & np.isfinite(y)
        if omit is not None:
            good &= np.rint((t - T0) / P) != omit
        if clip:
            from scipy.ndimage import median_filter

            r = y - median_filter(y, size=13, mode="nearest")
            good &= abs(r) < 8 * np.nanmedian(abs(r[good])) / 0.67449
        g = np.flatnonzero(good)
        part = np.floor((t[g] - origin) / block)
        groups = np.split(g, 1 + np.flatnonzero(np.diff(part)))
        self.parts = []
        rows = []
        k = 0
        for a in groups:
            if len(a) < 100 or np.ptp(t[a]) < 0.30:
                continue
            v = t[a] - t[a].mean()
            self.parts.append(
                (slice(k, k + len(a)), np.linalg.qr(np.vander(v, degree + 1))[0])
            )
            rows.append(a)
            k += len(a)
        self.index = np.concatenate(rows)
        self.t = t[self.index]
        self.y = self.project(y[self.index])

    def project(self, a):
        out = np.empty_like(a, dtype=float)
        for j, q in self.parts:
            v = a[j]
            out[j] = v - q @ (q.T @ v)
        return out

    def solve(self, f=F):
        m = self.project(basis(self.t, f))
        return np.linalg.lstsq(m, self.y, rcond=None)[0]

    def scan(self, offsets):
        # Same LS as solve(), vectorized over pairs for the local noise distribution.
        out = []
        for i in range(0, len(offsets), 16):
            off = offsets[i : i + 16]
            m = self.project(basis(self.t, (off[:, None] + F).ravel()))
            x = m.T.reshape(-1, 4, len(self.t))
            h = x @ x.transpose(0, 2, 1)
            b = (x @ self.y)[..., None]
            out.append(np.linalg.solve(h, b)[..., 0])
        return np.concatenate(out)


def blank():
    shifts = np.arange(25, 176) / 100
    offsets = np.r_[-shifts[::-1], shifts]
    clean = np.abs(offsets * P - np.round(offsets * P)) > 0.04 * P
    return offsets, clean


def blind(data):
    """Two steps of prewhitening. Only the binary ephemeris is given to the search."""
    from astropy.timeseries import LombScargle

    t, y = np.hstack([np.stack(curve) for curve in data.values()])
    h = basis(t, np.arange(1, 51) / 1.1057495)
    mat = np.column_stack((np.ones_like(y), h))
    grid = np.arange(12, 25, 0.001)
    found = []
    for _ in range(2):
        residual = y - mat @ np.linalg.lstsq(mat, y, rcond=None)[0]
        power = LombScargle(t, residual).power(grid, method="fast")
        f = grid[power.argmax()]
        found.append(f)
        mat = np.column_stack((mat, basis(t, np.array([f]))))
    v = np.linalg.lstsq(mat, y, rcond=None)[0][-4:]
    k = np.argsort(found)
    return np.array(found)[k], size(v)[k]
