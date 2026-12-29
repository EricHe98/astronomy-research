"""Compare fixed echo predictions against all measurements, including weak ones."""

import sys
import numpy as np
from velocity import obs, measure, extract, profile
from forecast import speed, bracket, D_PC, ANGLE, XY, REGION

OFFSETS = np.array(
    [
        [0.0, 0.0],
        [0.2, 0],
        [-0.2, 0],
        [0, 0.2],
        [0, -0.2],
        [0.4, 0],
        [-0.4, 0],
        [0, 0.4],
        [0, -0.4],
    ]
)


def peak(o, point, line):
    p, cov = measure(o, point, line=line)
    return p[0][0] if p else np.nan


def night(o, k, i):
    pos = XY[i] * (1 + ((10.45 if k == 2 else 10.65) / 145))
    ph, cov = measure(o, pos)
    po, co = measure(o, pos, line=1)
    if not ph:
        print("outside or missing", REGION[i], k, round(cov, 3))
        return np.full(9, np.nan)
    z = np.array([peak(o, pos + d, 0) for d in OFFSETS])
    y, _ = extract(o, pos)
    v = o[1][0]
    ok = abs(v - 90) <= 1000
    raw = v[ok][np.argmax(y[ok])]
    print(
        REGION[i],
        k,
        "Hb",
        np.round(ph, 1).tolist(),
        "raw",
        round(raw, 1),
        "OIII",
        np.round(po, 1).tolist(),
        "moves",
        np.round(z).astype(float),
        "cover",
        round(cov, 2),
    )
    return z


def scales(z):
    v = z[:, :, 0].mean(axis=0)
    spread = np.max(abs(z - v[None, :, None]), axis=(0, 2))
    return v, np.maximum(60, spread)


def report(z, indices):
    v, e = scales(z[:2])
    print("velocity", v.round(2), "error", e.round(2))
    for gamma in (90, 105.66, 28, 0):
        print("systemic", gamma)
        for d in list(D_PC) + [None]:
            pred = speed(d)[indices] if d else np.zeros(len(v))
            s = ((v - gamma - pred) / e) ** 2
            split = [s[::2].mean(), s[1::2].mean()] if len(indices) == 4 else [s.mean()]
            print(
                d,
                "resid",
                np.round(v - gamma - pred),
                "scores",
                np.round(split, 2),
                round(sum(split), 2),
            )


if __name__ == "__main__":
    idx = [4, 5] if "--west" in sys.argv else [0, 1, 2, 3]
    z = []
    for k in range(3):
        o = obs(k)
        z.append([night(o, k, i) for i in idx])
    report(np.asarray(z), idx)
