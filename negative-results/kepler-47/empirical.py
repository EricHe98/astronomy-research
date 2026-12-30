"""Retrospective matched test against APOGEE spectra of actual cool dwarfs."""

import numpy as np
from lines import pixels, project, projected, TARG, stars, template, correlation
from orbit import amps


def parab(c):
    d = c.argmax(1)
    i = np.arange(len(d))
    return (
        d
        - 240
        + 0.5 * (c[i, d - 1] - c[i, d + 1]) / (c[i, d - 1] + c[i, d + 1] - 2 * c[i, d])
    )


def empirical(k):
    m, b = pixels(k, "template")
    c = correlation(b, 3500, 5, 3).sum(1)
    g = parab(c)
    out = []
    for det in range(3):
        arr = b[:, det]
        xx = arr[:, 0]
        x = np.arange(np.floor(xx.min() - g.max()), np.ceil(xx.max() - g.min()) + 1)
        d, w = np.zeros((2, len(x)))
        for (a, y, z), v in zip(arr, g):
            w += np.interp(x, a - v, z, left=0, right=0)
            d += np.interp(x, a - v, y * z, left=0, right=0)
        f = d / np.maximum(w, 1)
        f[w < 0.05 * np.median(w)] = 0
        out.append((x, f))
    return out


def data(group):
    m, b = map(np.concatenate, zip(*(pixels(TARG, gr) for gr in group.split("+"))))
    s = stars().loc[TARG]
    u = projected(m[:, 0], s)
    return m, b, u


def prepare(m, b, u, vg=None, h=6):
    if vg is None:
        c = correlation(b, 5500, 4.5, 7).sum(1)
        v = parab(c)
        ka, g = np.polyfit(u, v, 1, w=c.max(1))
    else:
        g, ka = vg
    va = g + ka * u
    scores = []
    for j in range(3):
        arr = b[:, j]
        x, y, w = arr.transpose(1, 0, 2)
        remove = project(arr, va, h)
        scores.append((x, w, remove(y), remove))
    return g, ka, scores


def one(scores, u, g, k, tm):
    stat = []
    for (x, w, r, remove), (grid, values) in zip(scores, tm):
        t = np.interp(x - g + k * u[:, None], grid, values, left=0, right=0)
        tt = remove(t)
        stat.append(np.stack([np.sum(w * r * t, axis=1), np.sum(w * tt**2, axis=1)]))
    return np.array(stat).transpose(1, 0, 2)


def calc(z):
    n, p = z
    return np.array([n / np.sqrt(p), 100 * n / p, 100 / np.sqrt(p)])


def demo():
    models = [empirical(k) for k in (7603200, 8120608)]
    for group in ("fit", "reserve", "fit+reserve"):
        m, b, u = data(group)
        g, a, scores = prepare(m, b, u)
        print(group, g, a)
        for tm in models:
            z = one(scores, u, g, 87.67, tm)
            grid = np.arange(40, 146)
            r = np.array([calc(one(scores, u, g, k, tm).sum((1, 2))) for k in grid])
            i = r[:, 0].argmax()
            print(
                "at forecast z, % scale, % se",
                calc(z.sum((1, 2))).round(2),
                "bands",
                calc(z.sum(2))[0].round(2),
                "peak",
                grid[i],
                r[i].round(2),
            )


if __name__ == "__main__":
    demo()
