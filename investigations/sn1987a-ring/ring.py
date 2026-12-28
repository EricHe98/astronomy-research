"""Positive means the brightness pattern moved outwards. All shifts in mas."""

import csv

import numpy as np
from scipy.ndimage import map_coordinates
from scipy.signal import fftconvolve

with open("frames.csv") as f:
    table = {r["name"]: r for r in csv.DictReader(f)}


def load():
    with np.load("images.npz") as f:
        return [
            dict(
                name=n,
                time=float(table[n]["timmin"]),
                band=table[n]["filter"],
                **{k: f[k][i].astype(float) for k in f.files if k != "name"},
            )
            for i, n in enumerate(f["name"])
        ]


def band(data, k):
    return [r for r in data if r["band"] == str(k)]


def rot(a):
    return np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])


M = rot(np.deg2rad(-6.24)) @ np.diag([1, np.cos(np.deg2rad(42.85))])
R = np.arange(440, 1281, 4)


def profile(im, xy=(0, 0), mat=M):
    phi = (np.arange(24)[:, None] + (np.arange(13) + 0.5) / 13) * np.pi / 12
    unit = np.array([np.cos(phi), np.sin(phi)])
    u = (mat @ unit.reshape(2, -1)).reshape(*unit.shape)
    coords = 76 + (np.array(xy)[:, None, None, None] + u[:, :, :, None] * R) / 20
    return map_coordinates(im, coords[::-1], order=3).mean(axis=1)


def unit(v):
    z = v - v.mean(axis=-1, keepdims=True)
    return z / np.linalg.norm(z, axis=-1, keepdims=True)


def shift(a, b, lo=620, hi=1100):
    # shift trial centers symmetrically, correlate after profiling level and amplitude
    k = np.where((R >= lo) & (R <= hi))[0][::2]
    grid = np.arange(-120, 121, 8)
    j = grid[:, None] // 8
    corr = np.einsum("ijk,ijk->ij", unit(a[:, k - j]), unit(b[:, k + j]))
    i = np.argmax(corr, axis=1)
    best = grid[i].astype(float)
    for r, t in enumerate(i):
        if 0 < t < len(grid) - 1:
            l, c, h = corr[r, t - 1 : t + 2]
            best[r] += 4 * (l - h) / (l + h - 2 * c)
    return best


def pairs(x):
    return (x[:12] + x[12:]) / 2


def agg(x):
    return np.median(pairs(x))


def change(a, b, match=True, xy=(0, 0), lo=620, hi=1100, mat=M):
    def p(q, r):
        z = q["scene"]
        return profile(fftconvolve(z, r["psf"], "same") if match else z, xy, mat)

    return shift(p(a, b), p(b, a), lo, hi)


def optical(data):
    h = [a for a in band(data, 625) if a["time"] < 60000]
    q = [agg(change(h[0], b)) for b in h]
    x = np.array([a["time"] - h[0]["time"] for a in h]) / 365.25
    print("HST by date", np.round(q, 2), "fit", np.polyfit(x, q, 1))
    print("paired", np.round(pairs(change(h[0], h[-1])), 1))


if __name__ == "__main__":
    optical(load())
