"""Empirical controls on the detector, independent of the orbit fit."""

import numpy as np
from detect import *


def trial(d, n=36, verbose=True):
    obs = positions(d)
    out = {}
    for k in visits(d):
        refs = library(d, k)
        ex = d[k + "_exp"]
        mat = d[k + "_w"]
        # Stable per-visit randomization. Injections rotate the true field
        # placement without rotating glare, bleed artifacts or noise.
        rng = np.random.default_rng(472 + int.from_bytes(k.encode(), "big"))
        # Empirical PSF from the core of other, unsaturated Makemake images.
        # Slightly more extended than an unresolved moon.
        ok, xy, sn, diff, pts, p = obs[k]
        real = pts[0, :2] if ok else np.array([100.0, 100.0])
        layers, m, p = scan(d[k], refs, ex)
        off = [r for r in p if np.linalg.norm(r[:2] - real) > 3.0]
        false = [r for r in off if r[2] >= 6 and assess(layers, m, r)[0]]
        rows = []
        for l in range(n):
            r = rng.uniform(*[(3, 7), (7, 10), (10, 17)][l % 3])
            while True:
                angle = rng.uniform(-np.pi, np.pi)
                xy0 = r * np.array([np.cos(angle), np.sin(angle)])
                if np.linalg.norm(xy0 - real) > 5:
                    break
            ref = refs[rng.integers(len(refs))]
            # Delta-mag 7.80 (Parker). Truncate the template before it can
            # include an actual secondary. Independent extra source shot noise.
            psf = np.maximum(ref, 0) * (rho <= 4.5) * 10 ** (-0.4 * 7.80)
            fake = np.maximum(
                map_coordinates(psf, [Y + R - xy0[1], X + R - xy0[0]], order=3), 0
            )
            inn = ex * len(d[k + "_time"]) / 2
            a, b = rng.poisson(fake * inn, size=(2, *fake.shape)) / inn
            f = d[k] + np.stack([0.5 * (a + b), a, b])
            layers, m, p = scan(f, refs, ex)
            test = False
            err = np.nan
            for cand in p:
                if cand[2] < 6:
                    break
                if np.linalg.norm(cand[:2] - real) <= 3:
                    continue
                accept, w, _, _ = assess(layers, m, cand)
                if accept:
                    err = np.linalg.norm(mat @ (w[0, :2] - xy0))
                    test = err < 80
                    break
            rows.append([r, test, err])
        out[k] = (np.array(rows), len(false), len(off))
        if verbose:
            print(
                k,
                "false peaks",
                len(false),
                len(off),
                "recovered",
                np.sum(np.array(rows)[:, 1].reshape(-1, 3), 0),
            )
    return out


def summary(out):
    a = np.concatenate([v[0] for v in out.values()])
    print(
        "off source", sum(x[1] for x in out.values()), sum(x[2] for x in out.values())
    )
    for lo, hi in [(3, 7), (7, 10), (10, 17)]:
        sel = a[(a[:, 0] >= lo) & (a[:, 0] < hi)]
        e = sel[sel[:, 1] == 1, 2]
        print(
            "radius",
            lo,
            hi,
            len(e),
            len(sel),
            np.percentile(e, [50, 84, 95]).round(2) if len(e) else None,
        )


if __name__ == "__main__":
    summary(trial(dict(np.load("hst.npz"))))
