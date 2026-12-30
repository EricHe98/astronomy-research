"""Compare the width forecasts against independent, high-resolution spectra."""

import numpy as np
from astropy.io import fits
from obtain import C, download
from split import FROZEN, line
from calibrate import ROOT

URL = "https://mercatorvo.ster.kuleuven.be/getproduct/hermes/data/hermes/"
LIB = "https://set-p-stweb.bm.icts.kuleuven.be/spectra/"
OBS = {452186: "20130211", 584982: "20140903"}


def get(k):
    if k in OBS:
        name = f"{k:08d}_HRF_OBJ_ext_CosmicsRemoved_log_merged_cf.fits"
        url = URL + OBS[k] + "/reduced/" + name
    else:
        name = f"{k}_melchiors_spectrum.fits"
        url = LIB + name
    return (
        download(C / (name + ".xml"), url, {}, b"VOTABLE")
        if k in OBS
        else download(C / name, url, {}, b"SIMPLE")
    )


def raw(k):
    from astropy.table import Table

    p = get(k)
    a = Table.read(p, format="votable")
    h = p.read_bytes().split(b"<STREAM")[0]
    assert (
        (b"CCDM J04246+3358AB" in h and b"56334.997" in h)
        if k == 452186
        else (b"HD  27786" in h and b"56904.167" in h)
    )
    return a


def mel(k):
    p = get(k)
    return fits.getdata(p, 1)


from scipy.ndimage import gaussian_filter1d
from scipy.signal import correlate
from scipy.optimize import least_squares

C0 = 299792.458


def high(w, f, x):
    y = np.interp(x, w, f)
    g = np.isfinite(y)
    y = np.interp(x, x[g], y[g])
    y = np.clip(y, 0, 1.3 * np.median(y))
    fil = gaussian_filter1d(y, 90)
    return 1 - y / fil


def cc():
    u = mel(884752)
    obs = [(u["wave"].astype(float), u["flux_norm"].astype(float))]
    for k in OBS:
        a = raw(k)
        obs.append((np.array(a["spectral"]), np.ma.filled(a["flux"], np.nan)))
    blocks = []
    for a, b in [
        (4108, 4290),
        (4380, 4580),
        (4580, 4820),
        (4900, 5100),
        (5150, 5370),
        (5370, 5590),
        (5600, 5840),
        (5960, 6200),
        (6200, 6440),
        (6600, 6800),
    ]:
        x = np.exp(np.arange(np.log(a), np.log(b), 1 / C0))
        z = [high(*row, x) for row in obs]
        blocks.append(
            [
                correlate(d, z[0], mode="full", method="fft")[
                    len(x) - 1 - 130 : len(x) + 130
                ]
                / (z[0] @ z[0])
                for d in z
            ]
        )
    return np.array(blocks)


def profile(ccs, x0=15, region=35, rival=None):
    from scipy.interpolate import CubicSpline
    from scipy.ndimage import gaussian_filter1d

    v = np.arange(-130, 131)
    take = abs(v + 30) <= region
    w = v[take]
    a, b = ccs[1], ccs[2]
    ref = CubicSpline(v, a)

    def fit(p, full=False):
        mu, delta, ratio = p
        if rival == "gaussian":
            line = CubicSpline(v, gaussian_filter1d(a, delta / 2))(w - mu)
        elif rival == "rotation":
            x = v * 2 / delta
            k = np.sqrt(np.clip(1 - x * x, 0, None))
            k = k * (0.8 + 0.3 * np.pi * k)
            line = CubicSpline(v, np.convolve(a, k / k.sum(), mode="same"))(w - mu)
        else:
            line = ratio * ref(w - mu - 0.5 * delta) + (1 - ratio) * ref(
                w - mu + 0.5 * delta
            )
        X = np.c_[np.ones(len(w)), w + 30, line]
        z = np.linalg.lstsq(X, b[take], rcond=None)[0]
        r = b[take] - X @ z
        return (np.sqrt(np.mean(r * r)), w, X @ z) if full else r

    r = least_squares(fit, [1.0, x0, 0.5], bounds=([-10, 0.1, 0.1], [10, 50, 0.9]))
    return r.x, fit(r.x, True)


def crossed(profiles, delta, w=0.5, region=35):
    # Convolution commutes. Blur A by predicted splitting at B and vice
    # versa. Neither observation needs to be an unresolved single line.
    from scipy.interpolate import CubicSpline
    from scipy.optimize import minimize_scalar

    v = np.arange(-130, 131)
    take = abs(v + 30) <= region
    x = v[take]

    def mix(cc, d):
        f = CubicSpline(v, cc)
        return (1 - w) * f(v + d / 2) + w * f(v - d / 2)

    a, b = profiles[1:]
    ref = CubicSpline(v, mix(a, delta[1]))
    target = mix(b, delta[0])[take]

    def score(mu):
        X = np.c_[np.ones(len(x)), x + 30, ref(x - mu)]
        z = np.linalg.lstsq(X, target, rcond=None)[0]
        return np.sqrt(np.mean((target - X @ z) ** 2))

    return minimize_scalar(score, bounds=(-12, 12), method="bounded").fun


def test_profiles(profiles):
    from aliases import EXT

    p = profiles.mean(axis=0)
    pred = np.array([line(EXT, z) for z in FROZEN])
    scores = np.array([[crossed(c, d) for d in pred] for c in profiles])
    return pred, scores, np.array([crossed(p, d) for d in pred])


def joint_cc(profiles, locked=None, LD=0.6, region=40):
    # Independent descriptive check on a symmetric pair: convolve the
    # reference solar autocorrelation with rotation and Gaussian mismatch.
    from scipy.interpolate import CubicSpline

    x = np.arange(-130, 131)
    w = x[abs(x + 30) <= region]
    y = profiles[1:, abs(x + 30) <= region].T

    def calc(p, details=False):
        sigma, vsini = p[:2]
        r = x / vsini
        root = np.sqrt(np.clip(1 - r * r, 0, None))
        kern = 2 * (1 - LD) * root + np.pi * LD * root**2 / 2
        ac = gaussian_filter1d(profiles[0], sigma)
        ref = CubicSpline(x, np.convolve(ac, kern / kern.sum(), mode="same"))
        d = np.abs(locked) if locked is not None else p[4:]
        z = []
        for i in range(2):
            q = w - p[2 + i]
            X = np.c_[
                np.ones(len(w)), w + 30, 0.5 * (ref(q + d[i] / 2) + ref(q - d[i] / 2))
            ]
            z.append(X @ np.linalg.lstsq(X, y[:, i], rcond=None)[0])
        return (y - np.array(z).T).ravel()

    candidates = []
    for initial in [1.0, 10.0, 20.0]:
        x0 = np.array([3.0, 13.0, -30.0, -30.0, initial, 17.0])
        n = 4 if locked is not None else 6
        ans = least_squares(
            calc,
            x0[:n],
            bounds=([0.3, 1, -40, -40, 0, 0][:n], [25, 45, -22, -22, 60, 60][:n]),
        )
        candidates.append((np.sqrt(np.mean(ans.fun**2)), ans.x))
    return min(candidates, key=lambda s: s[0])
