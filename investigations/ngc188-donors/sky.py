"""Along-scan geometry, orbit search and velocity forecast without spectroscopic amplitudes."""

import numpy as np


def setup(x):
    t, deg, par, y, s = x[:, :5].T
    pa = np.deg2rad(deg)
    c, h = np.cos(pa), np.sin(pa)
    dt = (t - 57500.0) / 365.25
    A = np.column_stack((c, h, c * dt, h * dt, par)) / s[:, None]
    q = np.linalg.qr(A, mode="reduced")[0]
    return t, c, h, s, q, y / s - q @ (q.T @ (y / s))


def scan(x):
    # Circular Thiele-Innes model with the complete five-parameter null in each fit.
    t, c, h, s, q, r = setup(x)
    f = np.linspace(1 / 3000.0, 1 / 200.0, 1800)
    angle = 2 * np.pi * f[:, None] * (t - 57500)
    base = np.stack([np.sin(angle), np.cos(angle)], axis=-1) / s[:, None]
    B = np.concatenate([base * c[:, None], base * h[:, None]], axis=-1)
    B = B - q @ (q.T @ B)
    L = B.transpose(0, 2, 1)
    g = L @ r
    chi = np.sum(g * np.linalg.solve(L @ B, g[:, :, None])[:, :, 0], axis=1)
    k = chi.argmax()
    return 1 / f[k], chi[k], r @ r


import gzip
import json
from pathlib import Path

from velocities import ellipse, rv_samples, seed

N = 1024
D = 1.82
BENCH = [4348, 4970, 5350]
# 2026 BSS membership list, restricted to single-lined long-period systems.
MEMBERS = [2679, 4348, 4581, 4589, 4970, 5325, 5350, 5379, 5434, 8104]


def load():
    return {
        int(k): v
        for k, v in json.loads(gzip.decompress(Path("observations.json.gz").read_bytes())).items()
    }


def basis(x, z):
    t, c, h, s, q, r = setup(x)
    U, V = ellipse(t, z)
    return np.stack((U * c, U * h, V * h, -V * c), axis=-1) / s[:, None]


def solve(x, z, dy=0.0, free=False):
    # Profile the full range in cos(i). Project out the position, motion and
    # annual parallax afresh at every orbital shape, even for partial arcs.
    _, _, _, s, q, r = setup(x)
    m = basis(x, z)
    B = m - q @ (q.T @ m)
    L = B.transpose(0, 2, 1)
    G = L @ B
    h = np.einsum("jkn,jn->jk", L, r[None, :] + dy / s)
    if free:
        w = np.linalg.solve(G, h[..., None])[..., 0]
        matrix = np.stack([w[:, :2], np.c_[w[:, 3], -w[:, 2]]], axis=1)
        singular = np.linalg.svd(matrix, compute_uv=False)
        # Sign immaterial for the free model.
        return singular[:, 0], singular[:, 1] / singular[:, 0], np.sum(w * h, axis=1)
    g0 = G[:, :2, :2]
    g1 = G[:, :2, 2:] + G[:, 2:, :2]
    g2 = G[:, 2:, 2:]

    def profile(c):
        def elt(i, j):
            return g0[:, i, j, None] + c * (g1[:, i, j, None] + c * g2[:, i, j, None])

        a, b, d = elt(0, 0), elt(0, 1), elt(1, 1)
        u = h[:, 0, None] + c * h[:, 2, None]
        v = h[:, 1, None] + c * h[:, 3, None]
        det = a * d - b * b
        f = (u * d - v * b) / det
        g = (v * a - u * b) / det
        return u * f + v * g, f, g

    grid = np.linspace(-1, 1, 201)
    scores = profile(grid)[0]
    i = np.argmax(scores, axis=1)
    l, s0, u = scores[np.arange(len(i))[:, None], np.clip(i[:, None] + np.arange(-1, 2), 0, 200)].T
    shift = np.where((i == 0) | (i == 200), 0.0, 0.5 * (u - l) / np.maximum(2 * s0 - l - u, 1e-20))
    c = grid[i] + 0.01 * shift
    gain, f, g = [a[:, 0] for a in profile(c[:, None])]
    fit = B[0] @ np.array([f[0], g[0], f[0] * c[0], g[0] * c[0]])
    return np.hypot(f, g), c, gain, (r - fit) * s


def speed(z, a, c, d=D):
    return (
        2
        * np.pi
        * 1731.45684
        * a
        * d
        * np.sqrt(np.maximum(0.0, 1 - c * c) / (1 - np.sum(z[:, 2:4] ** 2, axis=1)))
        / z[:, 0]
    )


def predict(k, row, n=N, shape=None, block=182.625):
    rng = np.random.default_rng(531400 + k)
    if k == 5325 and shape is None:
        shape = seed(row["shape"])
    x = np.array(row["al"])
    z = rv_samples(row, n, rng) if shape is None else np.tile(shape, (n + 1, 1))
    # A fixed seed per star permits later paired propagation of the velocity
    # covariance. No fitted RV amplitude enters the astrometric regression.
    t, _, _, s, q, r = setup(x)
    _, _, _, err = solve(x, z[:1, :4])
    groups = np.unique(np.floor((t - 55197.5) / block), return_inverse=True)[1]
    ng = groups.max() + 1
    # Independent visit floor plus clustered model residuals. Keep the sampled
    # projection and annual alias, including zero forecasts at the physical edge.
    noise = s * rng.normal(size=(n, len(s))) + err * rng.normal(size=(n, ng))[:, groups] * np.sqrt(
        ng / (ng - 1)
    )
    a, c, gain, _ = solve(x, z[:, :4], np.vstack([np.zeros(len(s)), noise]))
    d = np.r_[D, np.random.default_rng(725).normal(D, 0.073, n)]
    K = speed(z, a, c, d)
    errK = np.sqrt(np.mean((K[1:] - K[0]) ** 2))
    ok = k != 5325 and len(t) >= 20 and gain[0] >= 25 and errK < 0.35 * K[0]
    return dict(
        z=z, a=a, c=c, K=K, d=d, errK=errK, ok=ok, gain=gain[0], chi=r @ r - gain[0], groups=ng
    )


def predictions(data):
    return {k: predict(k, v) for k, v in data.items() if "shape" in v and k != 5020}


def table(data, pred):
    out = ["wocs,N,period_d,a_mas,cos_i,delta_chi2,chi2,groups,K_pred_kms,rms_kms,pass"]
    for k, f in pred.items():
        out.append(
            f"{k},{len(data[k]['al'])},{f['z'][0, 0]:.7f},{f['a'][0]:.5f},{f['c'][0]:.5f},{f['gain']:.2f},{f['chi']:.2f},{f['groups']},{f['K'][0]:.4f},{f['errK']:.4f},{int(f['ok'])}"
        )
    return "\n".join(out) + "\n"


if __name__ == "__main__":
    data = load()
    text = table(data, predictions(data))
    print(text)
    with open("forecast.csv", "x", encoding="utf8") as f:
        f.write(text)
