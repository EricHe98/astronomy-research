"""Compare WD photospheres, a dwarf companion and a warm continuum."""

from functools import lru_cache

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.io.votable import parse_single_table
from gas_spx import DEC, RA, P
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import least_squares
from scipy.special import expit, logsumexp


def phot():
    ps = pd.read_csv(P / "ps1.csv").sort_values("nDetections").iloc[-1]
    gaia = pd.read_csv(P / "gdr3.csv").iloc[0]
    k = pd.read_csv(P / "gcs.csv").iloc[0]
    allwise = pd.read_csv(P / "allwise.csv")
    b = allwise.iloc[np.argmin(np.hypot(allwise.ra - RA, allwise.dec - DEC))]
    mag = np.r_[
        [ps[c + "MeanPSFMag"] for c in "grizy"],
        [gaia["phot_" + c + "_mean_mag"] for c in ["g", "bp", "rp"]],
        k.kapermag3,
        b.w1mpro,
        b.w2mpro,
    ]
    err = np.r_[
        [ps[c + "MeanPSFMagErr"] for c in "grizy"],
        [0.01] * 3,
        k.kapermag3err,
        b.w1sigmpro,
        b.w2sigmpro,
    ]
    return mag, err


def wd(kind):
    t = np.loadtxt(P / ("Table_" + kind), skiprows=2)
    grav = np.unique(t[:, 1])
    temp = np.unique(t[:, 0])
    grid = t.reshape(len(grav), len(temp), -1)
    assert np.all(grid[:, :, 0] == temp[None, :])
    return RegularGridInterpolator(
        (grav, temp), grid[:, :, [2, 30, 31, 32, 33, 34, 38, 39, 40, 16, 17, 18]]
    )


ext = np.array([3.61, 2.59, 1.91, 1.50, 1.25, 2.76, 3.29, 2.02, 0.35, 0.19, 0.15])


def fit(kind, tfix=None):
    model = wd(kind)
    mag, err = phot()

    def predict(x):
        g, t, p, e = x
        return model([[g, t if tfix is None else tfix]])[0, 1:] + 10 - 5 * np.log10(p) + ext * e

    def res(x):
        return np.r_[((mag - predict(x)) / np.hypot(err, 0.045))[:8], (x[2] - 4.7544) / 0.1776]

    q = least_squares(
        res,
        [8.0, 16000, 4.7544, 0.1],
        bounds=([7.0, 8500, 3.6, 0.0], [9.0, 35000, 6.0, 0.24]),
        x_scale="jac",
    )
    g, t, p, e = q.x
    if tfix is not None:
        q.x[1] = tfix
    return q.x, q.fun @ q.fun, model([[g, t if tfix is None else tfix]])[0, 0], predict(q.x)


KWW = np.array([632.5623, 309.54, 171.787]) * 1e6
RS = 6.957e8
PC = 3.08567758e16


def flux(mag):
    return KWW * 10 ** (-0.4 * mag)


@lru_cache
def band(name):
    table = parse_single_table(P / (name + ".xml"))
    params = {k.name: k.value for k in table.params}
    wl = table.array["Wavelength"].astype(float).data
    weight = (
        table.array["Transmission"].astype(float).data
        * np.gradient(wl)
        * wl ** int(params["DetectorType"])
    )
    with fits.open(P / "alpha_lyr_stis_011.fits") as h:
        ref = np.interp(wl, h[1].data["WAVELENGTH"], h[1].data["FLUX"])
    # Vega calibrated band integral. Input Planck fluxes below are microJy.
    scale = (
        weight / (weight @ ref) * float(params["ZeroPoint"]) * 1e6 * 2.99792458e18 / wl**2 * 1e-29
    )
    return wl / 1e4, scale


def blackbody(t, r, d, wl):
    nu = 299792458.0 / (wl * 1e-6)
    return (
        np.pi
        * 2
        * 6.62607015e-34
        * nu**3
        / 299792458.0**2
        / np.expm1(4.79924307e-11 * nu / t)
        * (RS * r / d / PC) ** 2
        * 1e32
    )


def bands(temps, d):
    y = []
    for k in ["K", "W1", "W2"]:
        wl, w = band(k)
        y.append(blackbody(temps[:, None], 1.0, d, wl) @ w)
    return np.stack(y, axis=1)


def field_dwarfs():
    seq = {}
    for line in (P / "dwarfs.txt").read_text().splitlines():
        v = line.split()
        if len(v) < 25 or not v[0].endswith("V") or v[0][0] not in "MLTY" or "." in v[0]:
            continue
        try:
            k, c1, c2 = map(float, v[22:25])
            seq[v[0]] = np.array([k, k - c1, k - c1 - c2])
        except ValueError:
            continue
    return seq


def quant(v, w):
    i = np.argsort(v)
    return np.interp([0.05, 0.5, 0.95], np.cumsum(w[i]) / w.sum(), v[i])


def wd_spectrum(kind, x, wl):
    g, t, p, e = x
    table = np.loadtxt(P / ("Table_" + kind), skiprows=2)
    grav = np.unique(table[:, 1])
    temp = np.unique(table[:, 0])
    # Approximate the smooth continuum using the Montreal i,z,y,J,H,K,W1,W2 anchors.
    grid = table.reshape(len(grav), len(temp), -1)[:, :, [32, 33, 34, 14, 15, 16, 17, 18]]
    mag = (
        RegularGridInterpolator((grav, temp), grid)([[g, t]])[0]
        + 10
        - 5 * np.log10(p)
        + e * np.r_[ext[2:5], 0.89, 0.56, ext[-3:]]
    )
    val = np.r_[[3631e6] * 3, 1530e6, 1019e6, KWW] * 10 ** (-0.4 * mag)
    wave = np.array([0.755, 0.87, 0.962, 1.25, 1.635, 2.201, 3.353, 4.603])
    val = np.r_[val, val[-1] * (4.603 / 5.2) ** 1.9]
    return np.exp(np.interp(np.log(wl), np.log(np.r_[wave, 5.2]), np.log(val)))


def evaluate(kind, tfix=None, floor=0.10):
    x, chi, m, pred = fit(kind, tfix)
    g, t, p, e = x
    d = 1000 / p
    r = np.sqrt(1.3271244e20 * m / (10**g * 0.01)) / RS
    mag, err = phot()
    star = flux(pred[-3:])
    obs = flux(mag[-3:])
    y = obs - star
    # Instrument, stellar model and non-simultaneity floor, plus photometric errors.
    sigma = np.hypot(obs * np.hypot(0.4 * np.log(10) * err[-3:], floor), 0.07 * star)
    att = 10 ** (-0.4 * ext[-3:] * e)
    temp = np.geomspace(500, 2500, 201)
    rad = np.geomspace(0.03, 1.5, 221)
    models = bands(temp, d)[:, None, :] * att * rad[None, :, None] ** 2
    chi2 = np.sum(((y - models) / sigma) ** 2, axis=-1)
    l = -0.5 * chi2
    wt = np.exp(l - logsumexp(l))
    i, j = np.unravel_index(np.argmin(chi2), chi2.shape)
    lum = (rad[None, :] / r) ** 2 * (temp[:, None] / t) ** 4
    dust = dict(
        logz=logsumexp(l) - np.log(l.size),
        t=quant(temp, wt.sum(axis=1)),
        r=quant(rad, wt.sum(axis=0)),
        fraction=quant(lum.ravel(), wt.ravel()),
        best=[temp[i], rad[j]],
        chi2=chi2[i, j],
        model=models[i, j],
        flat_ring_Rsun=r * (2 / (3 * np.pi)) ** (1 / 3) * (t / temp[i]) ** (4 / 3),
        isolated_grain_Rsun=0.5 * r * (t / temp[i]) ** 2,
    )
    seq = field_dwarfs()
    # Equal weight per integer subtype, scatter in luminosity (including distance)
    # and both colours, integrated with a fixed Gauss-Hermite product rule.
    u, w = np.polynomial.hermite.hermgauss(29)
    J = np.stack(np.meshgrid(u, u, u, indexing="ij"), axis=-1).reshape(-1, 3)
    prob = np.einsum("i,j,k->ijk", w, w, w).ravel() / np.pi**1.5
    dm = np.sqrt(2) * (J @ np.array([[0.36, 0.36, 0.36], [0.16, 0, 0], [0, 0, 0.16]]))
    ln = []
    for label, ab in seq.items():
        base = ab + 5 * np.log10(d / 10) + e * ext[-3:]
        scores = -0.5 * np.sum(((y - flux(base + dm)) / sigma) ** 2, axis=1)
        ln.append(logsumexp(scores, b=prob))
    best = list(seq)[np.argmax(ln)]
    alt = dict(
        logz=logsumexp(ln) - np.log(len(ln)),
        best=best,
        model=flux(seq[best] + 5 * np.log10(d / 10) + e * ext[-3:]),
        per_type=dict(zip(seq, ln)),
    )
    gap = dust["logz"] - alt["logz"]
    return dict(
        kind=kind,
        fixed=tfix,
        x=x,
        mass=m,
        Rsun=r,
        chi_optical=chi,
        pred_mag=pred,
        star=star,
        observed=obs,
        excess=y,
        error=sigma,
        abs_excess=-2.5 * np.log10(y / KWW) - 5 * np.log10(d / 10) - e * ext[-3:],
        dust=dust,
        dwarf=alt,
        gap=gap,
        conditional_weight=expit(gap + np.log([1.0, 1 / 99])),
    )


def grid():
    return [
        evaluate(k, t, f)
        for f in [0.10, 0.20]
        for k, t in [("DB", None), ("DB", 12370), ("DA", None), ("DA", 19510)]
    ]
