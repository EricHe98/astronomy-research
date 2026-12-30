from scipy.ndimage import shift
from scipy.signal import fftconvolve
import numpy as np
from measure import local
from scipy.ndimage import gaussian_filter
from polar import COEFF, fluxes, polar


def psf(a):
    # Estimate centering with the same estimator as the target
    p, sig = local(a, np.array([10.0, 10.0]), np.diag([-0.05, 0.05]))
    recent = shift(a.astype(float), (10 - p)[::-1], order=3)
    r = np.hypot(*np.mgrid[-10:11, -10:11])
    core = recent * np.clip(7.5 - r, 0, 1)
    return core / core.sum()


def cross(s, ps):
    kernels = [psf(a) for a in ps]
    ans = []
    for i, (im, p, mat, r) in enumerate(s):
        for j, ker in enumerate(kernels):
            if j != i:
                im = fftconvolve(im, ker, mode="same")
        ans.append((im, p, mat, r))
    return ans


def equal(s, ps, sigma=1.6, lam=0.015):
    # Common target kernel, zero frequency gain fixed at unity.
    ans = []
    for (im, p, mat, r), a in zip(s, ps):
        b = psf(a)
        v = np.pad(b, ((21, 21), (21, 21)))
        y, x = np.mgrid[-31:32, -31:32]
        g = np.exp(-0.5 * (x * x + y * y) / sigma**2)
        f = np.fft.fft2(np.fft.ifftshift(v))
        h = np.fft.fft2(np.fft.ifftshift(g / g.sum()))
        kernel = np.fft.fftshift(
            np.fft.ifft2(h * f.conj() / (abs(f) ** 2 + lam**2)).real
        )
        kernel *= np.clip(14.0 - np.hypot(x, y), 0, 1)
        kernel /= kernel.sum()
        ans.append((fftconvolve(im, kernel, mode="same"), p, mat, r))
    return ans


def transfer(s, old, new, r0, r1, lam=0.025, blur=0.60):
    # Rotate the *same sky* between analyzer orientations, transmitting each
    # component through the empirical late PSF. Linear aperture operator
    # commutes with the weighted sums after aligning on the nucleus.
    def response(roll):
        t = np.deg2rad(2 * (roll - 38.2 + np.arange(3) * 60.0))
        return np.stack([np.ones(3), np.cos(t), np.sin(t)], axis=1) / COEFF[:, None]

    change = response(r1) @ np.linalg.inv(response(r0))

    def ft(a):
        return np.fft.fft2(np.fft.ifftshift(np.pad(psf(a), 21)))

    x, y = np.mgrid[-31:32, -31:32]
    g = np.exp(-0.5 * (x * x + y * y) / blur**2)
    smooth = np.fft.fft2(np.fft.ifftshift(g / g.sum()))

    def run(a, b, i):
        k = ft(a)
        h = smooth * ft(b) * k.conj() / (abs(k) ** 2 + lam**2)
        m = np.fft.fftshift(np.fft.ifft2(h).real) * np.clip(14 - np.hypot(x, y), 0, 1)
        im, p, mat, r = s[i]
        return fftconvolve(im, m / m.sum(), mode="same"), p, mat, r

    return change, [[run(a, b, i) for i, a in enumerate(old)] for b in new]


def simulate(null, roll, u=0.52, r=0.09, mode="local"):
    change, kernels = null
    f = np.array([amp @ fluxes(t, u, r, mode=mode) for amp, t in zip(change, kernels)])
    return polar(f, roll)


def blur_scene(s, sigma=0.60):
    return [(gaussian_filter(z, sigma), p, m, w) for z, p, m, w in s]
