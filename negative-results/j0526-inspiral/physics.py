"""Observable phase checks, conditional mass estimates and alternative accelerations."""

import hashlib
import io
import zipfile

import numpy as np
import pandas as pd
import requests
from clocks import P0, T0, YEAR, components, phase
from obtain import C
from scipy.optimize import brentq


def lin():
    names = {
        "J0526_RV_bary_corrected.dat": "5eb3b0afecdb631f0e7b00bc4b81efc7",
        "light_curves.zip": "bce09f9ef1a772468384835e4af177c0",
    }
    for name, expected in names.items():
        dest = C / name
        if not dest.exists():
            obj = requests.get("https://zenodo.org/records/8074854/files/" + name, timeout=90)
            obj.raise_for_status()
            assert hashlib.md5(obj.content).hexdigest() == expected
            dest.write_bytes(obj.content)
        assert hashlib.md5(dest.read_bytes()).hexdigest() == expected
    rv = pd.read_csv(C / list(names)[0], sep=r"\s+", comment="#", names=["t", "y", "s", "source"])
    assert rv.source.value_counts().to_dict() == {"GTC/OSIRIS": 7, "Keck/LRIS": 6}
    rv["dt"] = np.where((rv.source == "Keck/LRIS") & (rv.t > rv.t.min()), 240, 180)
    data = [rv]
    with zipfile.ZipFile(C / "light_curves.zip") as z:
        for band in "gr":
            t, y, s = np.loadtxt(
                io.BytesIO(z.read("light_curves/Lijiang_J0526_" + band + ".dat"))
            ).T
            data.append(
                pd.DataFrame(dict(t=t, y=y - np.median(y), s=s, source="LJT " + band, dt=30))
            )
    a = pd.concat(data, ignore_index=True)
    a["t"] += 49999.5
    return a


def delay(t, fit, years=None):
    # Residual of a double-wave minimum with respect to a fixed linear ephemeris.
    t = np.asarray(t)
    v = fit["v"]
    p = P0 + 0.001 * v[1]
    dt = (t - T0) * 86400 - v[0]
    si, co = components(t, years) if years else (0 * t, 0 * t)
    n = (dt - si * v[3] - co * v[4]) / p
    factor = P0 / p * (1 - 1.0e-12 * v[2] * n)
    deriv = np.stack(
        [factor, 0.001 * n * factor, 0.5e-12 * P0 * n * n, si * factor, co * factor, 0 * t], axis=-1
    )
    cov = np.asarray(fit["formal"]) + np.asarray(fit["jack"])
    var = ((deriv @ cov) * deriv).sum(axis=-1)
    return (t - T0) * 86400 - P0 * phase(t, v, years) + 195.0, np.sqrt(np.maximum(0, var))


def check(a, fit):
    out = {}
    for key, d in a.groupby("source"):
        rv = "/" in key
        h = phase(d.t, fit["v"]) * 2 * np.pi
        s = d.s.to_numpy()
        y = d.y.to_numpy() / s
        dt = d.dt.to_numpy()
        cols = [np.ones(len(y))]
        for j in range(1, 2 if rv else 3):
            z = np.exp(1j * j * h) * np.sinc(j * dt / P0)
            cols.extend([z.imag, z.real] if rv else [z.real, z.imag])
        X = np.stack(cols, axis=1) / s[:, None]
        b = np.linalg.lstsq(X, y, rcond=None)[0]
        chi = np.sum((X @ b - y) ** 2)
        dof = len(y) - len(b)
        cov = np.linalg.inv(X.T @ X) * max(1, chi / dof)
        scale = P0 / (2 * np.pi) if rv else P0 / (4 * np.pi)

        def lag(c):
            if rv:
                return np.arctan(-c[-1] / c[-2]) * scale
            return np.arctan2(c[-1], c[-2]) * scale

        slope = np.array([-b[-1], b[-2]]) * scale / (b[-2:] @ b[-2:])
        err = np.sqrt(slope @ cov[-2:, -2:] @ slope)
        groups = np.arange(len(d)) if rv else np.floor((d.t - d.t.min()) * 86400 / 600).to_numpy()
        jk = []
        for g in np.unique(groups):
            m = groups != g
            jk.append(lag(np.linalg.lstsq(X[m], y[m], rcond=None)[0]))
        scatter = np.std(jk) * np.sqrt(len(jk) - 1)
        out[key] = dict(
            n=len(d),
            mid=d.t.mean(),
            chi=chi,
            dof=dof,
            fit=b,
            offset_s=lag(b),
            formal_s=err,
            delete_s=scatter,
            pred_s=delay(d.t.mean(), fit)[1],
        )
    t = 59193.54682
    out["ULTRASPEC"] = dict(
        mid=t,
        offset_s=((phase(t, fit["v"]) + 0.25) % 0.5 - 0.25) * P0,
        formal_s=0.00007 * 86400,
        pred_s=delay(t, fit)[1],
    )
    return out


SOLAR = 4.925490947e-6  # GM_sun/c^3 in seconds
C_KM = 299792.458


def mass(ground, outer):
    unit = (192 * np.pi / 5) * (2 * np.pi * SOLAR / P0) ** (5 / 3) * 1e12
    q = -ground["v"][2]
    k = 558.3
    mf = P0 / (2 * np.pi * SOLAR) * (k / C_KM) ** 3
    d = np.hypot(1.3503813, 0.8662870) / 1000
    shk = P0 * (d * np.pi / 648000 / (YEAR * 86400)) ** 2 * 3.08567758e13 * (1000 / 1.0064) / C_KM
    out = dict(
        rate_us_year=q * YEAR * 86400 * 1.0e-6,
        chirp=(np.array([q - ground["err"][2], q, q + ground["err"][2]]) / unit) ** 0.6,
        chirp5=(q / (1.05 * unit)) ** 0.6,
        mass_function=mf,
        mass_function_s=mf * 3 * 4.8 / k,
        shklovskii=shk,
        acceleration=-q * 1.0e-9 * C_KM / P0,
    )
    out["pairs"] = []
    for a, b in [(0.26, 0.71), (0.36, 0.735), (0.38, 0.89)]:
        mc = (a * b) ** 0.6 / (a + b) ** 0.2
        out["pairs"].append(
            dict(
                masses=[a, b],
                chirp=mc,
                rate=-unit * mc ** (5 / 3),
                separation_km=C_KM * (SOLAR * (a + b) * (P0 / (2 * np.pi)) ** 2) ** (1 / 3),
            )
        )
    tau = np.linalg.norm(outer["v"][3:5])
    f3 = 4 * np.pi**2 * tau**3 / ((15 * YEAR * 86400) ** 2 * SOLAR)
    out["pure15"] = dict(
        seconds=tau,
        au=tau / 499.005,
        minimum_mass=brentq(lambda m: m**3 / (1.095 + m) ** 2 - f3, 0, 5),
        systemic_K=2 * np.pi * C_KM * tau / (15 * YEAR * 86400),
    )
    return out
