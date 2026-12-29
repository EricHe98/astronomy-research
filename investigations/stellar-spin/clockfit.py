"""Differential timing of low and high harmonics. Time in BJD TDB - 2457000."""

import itertools
from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.signal import find_peaks

P = 1.538736
M = 2580.715
P1 = -1.51e-8
P2 = -3.07e-12
MIN = P * 1440
SHARP = (5, 25)
BROAD = (1, 3)


def correction(t, p=P, d=P1, e=P2, m=M):
    x = (np.asarray(t) - m) / p
    return -(d * x**2 / 2 + e * p * x**3 / 6)


def basis(phi, n=30):
    k = np.arange(1, n + 1)
    return np.exp(2j * np.pi * np.outer(phi, k)) * np.sinc(k / 720 / P)


def sky(t, days=5.0, deg=2):
    blocks = np.r_[0, 1 + np.flatnonzero(np.diff(t) > 0.3), len(t)]
    parts = []
    for a, b in itertools.pairwise(blocks):
        n = max(1, round((t[b - 1] - t[a]) / days))
        edges = np.searchsorted(t, np.linspace(t[a], t[b - 1] + 1e-6, n + 1))
        for i, j in itertools.pairwise(edges):
            if i == j:
                continue
            bkg = np.zeros((len(t), deg + 1))
            x = (t[i:j] - t[i]) / max(t[j - 1] - t[i], 1.0e-5)
            bkg[i:j] = np.polynomial.legendre.legvander(2 * x - 1, deg)
            parts.append(bkg)
    return np.hstack(parts)


def search(d):
    from astropy.timeseries import LombScargle

    t, y = d[:, 0], d[:, 3]
    # A period-blind polynomial per spacecraft interval, then four harmonics.
    keep = np.isfinite(y)
    t, y = t[keep], y[keep]
    a = sky(t, days=12.0)
    y = y - a @ np.linalg.lstsq(a, y, rcond=None)[0]
    keep = abs(y - np.median(y)) < 9 * 1.4826 * np.median(abs(y - np.median(y)))
    freq = np.linspace(0.35, 2.10, 8751)
    ls = LombScargle(t[keep], y[keep], nterms=4)
    power = ls.power(freq, method="fastchi2")
    peaks = find_peaks(power, distance=50)[0]
    idx = peaks[np.argsort(-power[peaks])][:4]
    return np.stack([1 / freq[idx], power[idx]], axis=1)


def harm(beta, n=30):
    return beta[:n] - 1j * beta[n : 2 * n]


@dataclass
class Fit:
    time: np.ndarray
    flux: np.ndarray
    x: np.ndarray
    ok: np.ndarray
    beta: np.ndarray
    resid: np.ndarray
    phase: np.ndarray
    z: np.ndarray


def fit(d, col=1, days=5, deg=2, limit=7, curve=False, n=30):
    good = np.isfinite(d[:, col])
    t, y = d[good, 0], d[good, col]
    phase = (t - M) / P
    if curve:
        phase += correction(t) - correction(t.mean())
    h = basis(phase, n)
    x = np.column_stack((h.real, h.imag, sky(t, days, deg)))
    ok = np.ones(len(t), bool)
    for j in range(3):
        a = x[ok]
        beta = np.linalg.lstsq(a, y[ok], rcond=None)[0]
        r = y - x @ beta
        if j < 2:
            ok = abs(r) < limit * 1.4826 * np.median(abs(r))
    return Fit(t, y, x, ok, beta, r, phase, harm(beta, n))


def align(a, b, band=SHARP, full=False):
    lo, hi = band
    k = np.arange(lo, hi + 1)
    a, b = a[k - 1], b[k - 1]
    u = a.conj() * b
    norm = np.linalg.norm(a) * np.linalg.norm(b)

    def corr(t):
        return np.real(u @ np.exp(-2j * np.pi * k * t)) / norm

    grid = np.arange(-1024, 1024) / 2048
    c = np.fft.fftshift(np.fft.fft(np.r_[np.zeros(lo), u], 2048)).real / norm
    idx = find_peaks(np.r_[c[-1], c, c[0]])[0] - 1
    idx = idx[np.argsort(-c[idx])]

    def refine(j):
        s = grid[j]
        q = minimize_scalar(
            lambda x: -corr(x),
            bounds=(s - 0.0006, s + 0.0006),
            method="bounded",
            options={"xatol": 1.0e-12},
        )
        assert q.success
        return (q.x + 0.5) % 1 - 0.5, -q.fun

    best, cc = refine(idx[0])
    if full:
        other = refine(idx[1]) if len(idx) > 1 else (np.nan, np.nan)
        return np.array(
            [
                best * MIN,
                cc,
                cc * np.linalg.norm(b) / np.linalg.norm(a),
                other[0] * MIN,
                other[1],
            ]
        )
    return best * MIN


def leave_out(f, span, offset=0.0):
    # One interval, or contiguous groups of full rotations, per deletion.
    labels = np.cumsum(np.r_[False, np.diff(f.time) > 0.3])
    if span:
        labels = np.column_stack((labels, np.floor((f.phase + offset) / span)))
        labels = np.unique(labels, axis=0, return_inverse=True)[1]
    y, x, ok = f.flux, f.x, f.ok
    xx = x[ok].T @ x[ok]
    xy = x[ok].T @ y[ok]
    out = []
    for j in np.unique(labels):
        take = (labels == j) & ok
        if take.sum() < 150:
            continue
        a = x[take]
        # Drop empty local polynomial columns too.
        gram = xx - a.T @ a
        use = np.diag(gram) > 0.01
        m = gram[use][:, use]
        if np.linalg.cond(m) > 1e9:
            continue
        v = np.linalg.solve(m, (xy - a.T @ y[take])[use])
        out.append(harm(v))
    return np.asarray(out)


def jack(f, reference, band):
    out = []
    for span, offset in [(1, 0), (2, 0), (3, 0), (2, 1), (0, 0)]:
        z = leave_out(f, span, offset)
        shifts = np.array([align(reference, b, band) for b in z])
        assert len(z) >= 2
        out.append(
            [
                len(z),
                np.std(shifts) * np.sqrt(len(z) - 1),
                np.max(abs(shifts - align(reference, f.z, band))),
            ]
        )
    return np.asarray(out)
