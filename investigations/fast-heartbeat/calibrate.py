"""Inject pixelized, asymmetric stars into measured control-frequency images."""

import numpy as np
from scipy.special import ndtr
from locate import stack, grid
from spatial import compute, GROUPS, NEAR, ARC, project_maps

OLD = [[s for s in S if s not in (8, 11, 37, 39)] for S in GROUPS[:2]]
ZERO = np.zeros((1, 2))
ALL = np.arange(2 + 2 * len(NEAR))


def profiles(xy, uv, theta):
    # Pixel-integrated core and a decentered wing. Input widths vary.
    def part(p, x, y):
        d = xy[None] - p[:, None]
        w = np.column_stack([x, y])
        return np.prod(
            ndtr((d + 0.5) / w[:, None]) - ndtr((d - 0.5) / w[:, None]), axis=-1
        )

    a, b = 0.63 + 0.13 * np.cos(theta), 0.69 + 0.09 * np.sin(theta)
    return 0.84 * part(uv, a, b) + 0.16 * part(
        uv + 0.3 * np.c_[np.sin(theta), np.cos(theta)], 1.7 * a, 1.8 * b
    )


def injected(obs, strengths=(0.2, 0.59, 1.0), seed=2119):
    # Linear maps retain additive signals at their own frequency exactly after
    # fitting nuisance trends. The assumed 900 e-/s scale is checked on n=25
    # using these same images. Injection precedes the spatial matched filter.
    from spatial import response

    rng = np.random.default_rng(seed)
    n = len(NEAR)
    angle = rng.uniform(0, 2 * np.pi, (2, n))
    c = np.stack([np.cos(angle), np.sin(angle)], axis=-1)
    uv = rng.uniform(-2.8, 2.8, (n, 2))
    g = grid(5.8, 0.4)
    sigma = []
    data = stack(obs, g, ALL)
    noise = data[:, :, 0, :] ** 2 + data[:, :, 1, :] ** 2
    null = noise[:, 2:].reshape(len(data), 2, n, -1).sum(axis=(0, 1))
    threshold = np.quantile(null.max(1), 0.99, method="higher")
    # Each injected pair uses that pair's actual non-Gaussian sky noise.
    for season in sorted(set(int(o["season"]) for o in obs)):
        shape = 0.0
        T = 0.0
        for o in obs:
            if int(o["season"]) != season:
                continue
            k = o["ok"]
            theta = rng.uniform(0, 2 * np.pi, n)
            pr = profiles(o["xy"][k], uv, theta)
            shape += o["weight"] * (pr @ response(o["xy"][k], g).T)
            T += o["weight"]
        sigma.append(shape / np.sqrt(T))
    base = data[:, 2:].reshape(len(data), 2, n, 2, -1)
    signal = (
        np.array(sigma)[:, None, :, None, :]
        * c[None, :, :, :, None]
        * np.array([1, 0.28 / 0.59])[None, :, None, None, None]
    )
    output = []
    for a in strengths:
        test = np.sum((base + 0.90 * a * signal) ** 2, axis=(0, 1, 3))
        j = np.argmax(test, axis=1)
        err = np.linalg.norm(g[j] - uv, axis=1) * ARC
        good = test.max(1) > threshold
        output.append(
            [
                a,
                int(sum(good)),
                int(sum(good & (err < 0.5 * ARC))),
                *np.percentile(err, [50, 90]),
            ]
        )
    return np.array(output)


def fixed(obs):
    p = project_maps(obs, ZERO, ALL)[:, :, 0]
    a = np.linalg.norm(p, axis=1)
    return a[:2], np.percentile(a[2:].reshape(2, -1), [50, 95, 100], axis=1)


if __name__ == "__main__":
    early = compute(GROUPS[0] + GROUPS[1], "fast")
    print(
        "injected amplitude, above cutoff, recovered and within half pixel, median/p90 err arcsec"
    )
    print(injected(early))
    for S in OLD:
        obs = compute(S, "fast")
        print("published sectors", S, fixed(obs))
        print(
            "stress",
            [
                (
                    k,
                    np.linalg.norm(
                        project_maps(compute(S, k), ZERO, [0, 1])[:, :, 0], axis=1
                    ),
                )
                for k in ["plain", "away"]
            ],
        )
