"""Orbit forecasts and observer-projected ARAS velocity checks. Dates HJD minus 2400000."""

from pathlib import Path
import numpy as np
import pandas as pd

LONG = [5689.2, 45681, 4.45, 0.122, 216.9]
SHORT = [750.1, 47293.5, 2.87, 0.330, 229.5]
CIRC = [749.8, 46823.2, 2.87, 0, 0]


def wave(t, P, T, K, e, w):
    M = 2 * np.pi * (np.asarray(t) - T) / P
    E = M.copy()
    for _ in range(8):
        E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    nu = np.arctan2(np.sqrt(1 - e * e) * np.sin(E), np.cos(E) - e)
    return K * (np.cos(nu + np.radians(w)) + e * np.cos(np.radians(w)))


def short(t):
    return wave(t, *SHORT)


def nights(star, folder=Path(".")):
    d = pd.read_csv(folder / (star + ".csv"))
    v = d[["v1", "v2", "v3"]].to_numpy()
    d["raw"] = np.median(v, axis=1)
    d["rv"] = d.raw - d.ref
    d["simple"] = d.raw - d.air2
    for k in (1, 2, 3):
        d[f"band{k}"] = d[f"v{k}"] - d.ref
    ok = (
        (d.r2 > 0.70)
        & (d.qref > 0.75)
        & (d[["q1", "q2", "q3"]].median(axis=1) > 0.65)
        & (np.ptp(v, axis=1) < 6)
    )
    x = (
        d[ok]
        .groupby(["obs", d.jd.astype(int)], as_index=True)
        .median(numeric_only=True)
        .reset_index(level=0)
        .sort_values("hjd")
    )
    g = x.groupby("obs").hjd
    keep = (g.transform("size") >= 5) & (
        (g.transform("max") - g.transform("min")) >= 300
    )
    print(
        star,
        len(d),
        "spectra",
        sum(ok),
        "quality",
        len(x),
        "observer nights",
        sum(keep),
        "eligible",
        x[keep].obs.value_counts().to_dict(),
    )
    return x[keep].copy()


def offsets(o):
    return np.stack([o == z for z in np.unique(o)], axis=1).astype(float)


def remove(A, y):
    return y - A @ np.linalg.lstsq(A, y, rcond=None)[0]


def scan(t, y, A, pr=np.linspace(1 / 1200, 1 / 150, 6000)):
    P = np.linalg.qr(A)[0]
    y = y - P @ (P.T @ y)
    M = np.exp(2j * np.pi * pr[:, None] * (t - np.mean(t)))
    B = np.stack([M.real, M.imag], axis=-1)
    B -= P @ (P.T @ B)
    cf = np.linalg.pinv(B) @ y
    r = y - (B @ cf[:, :, None])[:, :, 0]
    cost = np.sum(r * r, axis=1)
    j = cost.argmin()
    alt = np.abs(pr / pr[j] - 1) > 0.05
    i = np.where(alt, cost, np.inf).argmin()
    return [
        1 / pr[j],
        np.linalg.norm(cf[j]),
        np.sqrt(cost[j] / len(y)),
        1 - cost[j] / (y @ y),
        1 / pr[i],
        1 - cost[i] / (y @ y),
    ], r[j]


def season(t):
    return np.floor((t - 51740) / 365.25).astype(int)


def simulations(t, A, r, signal, noise=1.5, n=4096):
    # Randomize the signs of entire one-year residual blocks.
    b, k = np.unique(season(t), return_inverse=True)
    rng = np.random.default_rng(38107)
    y = remove(A, r[:, None] * rng.choice([-1, 1], (len(b), n))[k])
    m = remove(A, signal)
    delta = (2 * m @ y - m @ m) / noise**2
    return len(b), sum(delta >= 9), sum(delta + 2 * (m @ m) / noise**2 >= 9)


def bench(star, folder=Path(".")):
    d = nights(star, folder)
    t = d.hjd.to_numpy()
    A = offsets(d.obs.to_numpy())
    for col in ["raw", "simple", "rv"]:
        fit, r = scan(t, d[col].to_numpy(), A)
        print(col, np.round(fit, 4))
    pred = short(t)
    v = remove(A, pred)
    response = remove(A, (d.added - d.rv).to_numpy())
    print(
        "shift response",
        round(v @ response / (v @ v), 4),
        "rms",
        round(np.mean((response - v) ** 2) ** 0.5, 4),
    )
    rates = simulations(t, A, r, pred)
    print("blocks, null and recovered (gain >= 9)", rates)
    assert rates == ({"egand": (8, 0, 4096), "tcrb": (9, 8, 3719)}[star])
    return fit
