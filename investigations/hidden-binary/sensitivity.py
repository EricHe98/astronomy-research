"""Retrospective velocity checks with different assumptions about masks and templates."""

import numpy as np
from spectra import prepare, common, CK, V
from tracks import interp, signal, peak, VEL, fit, SPEED, GAMMA
from reduce import BANDS, makebank, empirical
from rivals import projected


def observed():
    # Replace the theoretical K spectrum with a real one.
    m, x, y, w = prepare("4", "NEID")
    d = np.load("neid.npz")
    out = []
    for name in ("HD 219134", "HD 32147", "HD 185144"):
        packs = []
        for j, (l, h) in enumerate(BANDS["NEID"]):
            g, z, e, p = common(x, y, w, l, h)
            va = peak(V, np.average(d["primary"][j], axis=0, weights=e))
            proj = projected(g, p, va, 1.35)
            a = np.arange(g[0] - 200, g[-1] + 201)
            b = empirical(a, name)
            bank = proj(b[(g[None, :] - a[0] - VEL[:, None]).astype(int)])
            packs.append((proj(z) @ bank.T, bank @ bank.T, e))
        out.append(fit(packs, signal(m[:, 0])))
    return np.array(out)


def paired():
    # Each wavelength can enter even if some visits are masked. Pair weights
    # w_i*w_j/sum(w) implement weighted centering before the extra nuisance
    # projection. Fit a new broad-line change for every band and pair.
    m, x, y, w = prepare("4", "APOGEE")
    d = np.load("apogee.npz")
    u = signal(m[:, 0])
    size = len(u)
    k, gamma = np.meshgrid(SPEED, GAMMA, indexing="ij")
    v = k[:, :, None] * u + gamma[:, :, None]
    pair = np.array(np.triu_indices(size, 1)).T
    # one exact grid of numerators and powers, grouped by chip
    result = np.zeros((3, 2, len(SPEED), len(GAMMA)))
    kept = []
    for j, (l, h) in enumerate(BANDS["APOGEE"]):
        use = (x > CK * np.log(l)) & (x < CK * np.log(h))
        ew = (w[:, use] > 0).sum(axis=1) >= 400
        a = w[:, use] * ew[:, None]
        a = np.minimum(a, 3 * np.median(a[a > 0]))
        va = peak(V, d["primary"][j, ew].mean(axis=0))
        base = makebank(x[use], 4800, 10, 5.7)
        grid = x[use]
        data = y[:, use]
        kept.append(((a > 0).sum(axis=0) >= 2).sum())
        for i, o in pair:
            weight = a[i] * a[o] / np.maximum(a.sum(axis=0), 1e-8)
            ok = weight > 0
            if ok.sum() < 200:
                continue
            project = projected(grid[ok], weight[ok], va, 5.7)
            t = project(base[:, ok])
            ydiff = project(data[i, ok] - data[o, ok])
            n = t @ ydiff
            gram = t @ t.T
            ii, r = interp(v[:, :, i])
            jj, s = interp(v[:, :, o])

            def dot(ii, r, jj, s):
                return (1 - r) * ((1 - s) * gram[ii, jj] + s * gram[ii, jj + 1]) + r * (
                    (1 - s) * gram[ii + 1, jj] + s * gram[ii + 1, jj + 1]
                )

            result[j, 0] += (
                n[ii] * (1 - r) + n[ii + 1] * r - n[jj] * (1 - s) - n[jj + 1] * s
            )
            result[j, 1] += (
                dot(ii, r, ii, r) + dot(jj, s, jj, s) - 2 * dot(ii, r, jj, s)
            )
    return result, kept


def best(grid):
    n, w = grid
    z = n / np.sqrt(np.maximum(w, 1e-7))
    i, j = np.unravel_index(z.argmax(), z.shape)
    return np.array([SPEED[i], GAMMA[j], z[i, j], n[i, j] / w[i, j]])


if __name__ == "__main__":
    res, kept = paired()
    print(kept, best(res.sum(axis=0)), [best(z) for z in res], flush=True)
    stars = observed()
    print(stars)
    np.savez_compressed(
        "sensitivity.npz", stars=stars, kept=kept, pairs=res.astype("f4")
    )
