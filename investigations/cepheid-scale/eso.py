"""Targeted external checks. These measurements are deliberately outside the mass fit."""

import numpy as np

PRODUCTS = [
    "2021-12-15T20:32:44.326",
    "2021-12-15T20:32:44.329",
    "2021-12-22T01:03:52.808",
    "2022-05-20T14:42:27.489",
    "2022-05-20T14:58:24.844",
]
LINES = (4026.19, 4387.93, 4471.47, 4201.0, 4320.0)


def extract(C, download):
    from astropy.io import fits

    out = {}
    spectra = []
    for i, stamp in enumerate(PRODUCTS):
        k = "ADP." + stamp
        p = download(
            C / (k.replace(":", "_") + ".fits"),
            "https://dataportal.eso.org/dataPortal/file/" + k,
            {},
            b"SIMPLE",
        )
        with fits.open(p) as h:
            r = h[0].header
            if i < 2:
                assert r["OBJECT"] == "FN_Vel" and int(r["MJD-OBS"]) == 59258
                w = h["OI_WAVELENGTH"].data["EFF_WAVE"].astype(float)
                t = h["OI_T3"].data
                d = h["OI_VIS2"].data
                assert not t["FLAG"].any() and not d["FLAG"].any()
                out[f"cp{i}"] = np.column_stack(
                    [
                        np.tile(w, len(t)),
                        *[np.repeat(t[k + "COORD"], len(w)) for k in ["U1", "V1", "U2", "V2"]],
                        t["T3PHI"].ravel(),
                        t["T3PHIERR"].ravel(),
                    ]
                )
                out[f"vis{i}"] = np.column_stack(
                    [
                        np.tile(w, len(d)),
                        *[np.repeat(d[k + "COORD"], len(w)) for k in ["U", "V"]],
                        d["VIS2DATA"].ravel(),
                        d["VIS2ERR"].ravel(),
                    ]
                )
            else:
                assert (
                    r["OBJECT"] == "V FN Vel"
                    and abs(r["ESO TEL TARG ALPHA"] - 94841.489) < 0.001
                    and abs(r["ESO TEL TARG DELTA"] + 553110.351) < 0.01
                )
                assert int(r["MJD-OBS"]) == [59569, 59677, 59696][i - 2]
                w, f = [np.array(h[1].data[k][0], float) for k in ["WAVE", "FLUX"]]
                if i == 2:
                    assert r["SPECSYS"] == "BARYCENT"
                else:
                    assert r["SPECSYS"] == "TOPOCENT"
                    w *= 1 + r["ESO QC VRAD BARYCOR"] / 299792.458
                use = np.isfinite(f) & (np.min(np.abs(w[:, None] - LINES), axis=1) < 7)
                spectra.append(np.c_[w[use], f[use]])
    # Retain correlation curves, not spectra.
    out["cc"] = np.round(correlate(spectra), 7)
    return out


def correlate(spec):
    def sample(i, t):
        w, y = spec[i].T
        m = np.interp(t, w, y)
        return (m - m.mean()) / np.linalg.norm(m - m.mean())

    out = []
    for line in LINES:
        t = np.arange(line - 5, line + 5, 1.2 / 299792.458 * line)
        template = sample(0, t)
        out.append(
            [
                [template @ sample(j, t * (1 + rv / 299792.458)) for rv in range(-75, 76)]
                for j in (1, 2)
            ]
        )
    return np.array(out)


def optics(a, i):
    from scipy.special import j1

    def vis(u, v, w, frac, sign):
        arg = np.pi * 0.18 * np.hypot(u, v) / w * 4.84813681e-9
        ph = 2 * np.pi * (0.495 * u + 0.126 * v) / w * 4.84813681e-9
        return (1 - frac) * 2 * j1(arg) / arg + frac * np.exp(-1j * ph * sign)

    def score(frac, sign=1):
        w, b, c, d, e, y, dy = a[f"cp{i}"].T

        def z(u, v):
            return vis(u, v, w, frac, sign)

        model = np.angle(z(b, c) * z(d, e) * z(b + d, c + e).conj(), deg=True)
        lam, u, v, s, ds = a[f"vis{i}"].T
        r = s - abs(vis(u, v, lam, frac, sign)) ** 2
        r -= np.average(r, weights=ds**-2)
        return np.max(abs(model)), np.sum(((y - model) / dy) ** 2), np.sum((r / ds) ** 2)

    return np.array([score(0), score(0.02), score(0.02, -1), score(0.03), score(0.03, -1)])
