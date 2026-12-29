"""Blind, separate line searches on the ESO log-wavelength grid."""

import numpy as np
from scipy.ndimage import median_filter
from scipy.signal import correlate, find_peaks
from obtain import grid, C_KMS, STEP

BETA = 0.2647
GAMMA = 1 / np.sqrt(1 - BETA**2)
LINES = dict(
    Ha=656.281, Hb=486.133, Pb=1281.81, Pa=1875.10, He=1083.03, Pg=1093.81, He2=468.57
)
# Fixed local absorption, emission and low-transmission zones, topocentric air nm
BAD = [
    (409, 412),
    (432.6, 435.6),
    (446.1, 448.3),
    (463, 465.7),
    (467.4, 469.7),
    (483.8, 488.6),
    (491.3, 493.1),
    (500.5, 502.6),
    (516.2, 517.8),
    (577.3, 578.6),
    (585.4, 590.6),
    (626.7, 629.6),
    (649.7, 662.8),
    (666.6, 669.2),
    (686, 695.7),
    (704.9, 708.2),
    (716, 717.9),
    (723, 724.5),
    (727.1, 729.15),
    (758.2, 770.5),
    (776, 778.5),
    (1001, 1009),
    (1028.9, 1033.3),
    (1064.2, 1069.7),
    (1077, 1090),
    (1090.1, 1097.6),
    (1110, 1112),
    (1115, 1119),
    (1125, 1132.5),
    (1165, 1171.3),
    (1275, 1289),
    (1337, 1475),
    (1785, 1951),
    (2052, 2066),
    (2109, 2117),
    (2154, 2178),
]


def forecast(t):
    a, b = np.deg2rad([78.05, 20.92])
    phi = 0.61 + (t - 57894.26665) / 162.375
    mu = np.sin(a) * np.sin(b) * np.cos(2 * np.pi * phi) + np.cos(a) * np.cos(b)
    return GAMMA * (1 + np.array([-1, 1]) * BETA * abs(mu)) - 1


def arm_of(line, z):
    w = LINES[line] * (1 + z)
    return "UVB" if w < 546 else "VIS" if w < 1002 else "NIR"


def data(a, t, arm):
    key = f"{t}_{arm}"
    x = grid(arm)
    f, err, n = a[key].astype(float)
    use = (f > 0) & np.isfinite(f + err)
    fill = np.interp(x, x[use], f[use])
    base = median_filter(fill, size=151)
    good = use & (err < 0.1 * base)
    for l, r in BAD:
        good &= (x < l) | (x > r)
    vbc = float(a[key + "_meta"][5])
    return x * (1 + vbc / C_KMS), f / base - 1, good, base, err


def filters(y, ok, span=4400, widths=(320, 480, 640, 880, 1120, 1440)):
    # Partial out continuum and slope locally before testing each Gaussian.
    k = np.arange(-(span // STEP), span // STEP + 1) * STEP
    w = np.ones(len(k))
    u = k / span
    p = np.where(ok, np.clip(y, -0.35, 2), 0.0)

    def cross(x, f):
        return correlate(x.astype(float), f, mode="same", method="direct")

    a, b, c = [cross(ok, v) for v in (w, u, u * u)]
    d, e = [cross(p, v) for v in (w, u)]
    det = np.maximum(a * c - b * b, 1e-8)
    gain = []
    height = []
    cover = []
    for s in widths:
        g = np.exp(-0.5 * (k / s) ** 2)
        gg = cross(ok, g * g)
        h, i = cross(ok, g), cross(ok, g * u)
        l = (c * h - b * i) / det
        m = (a * i - b * h) / det
        power = np.maximum(gg - l * h - m * i, 1e-6)
        dot = cross(p, g) - l * d - m * e
        frac = gg / (g @ g)
        valid = (a >= 0.45 * len(k)) & (frac >= 0.55) & (power > 0.27 * (g @ g))
        gain.append(np.where(valid, dot / np.sqrt(power), -1e5))
        height.append(dot / power)
        cover.append(frac)
    j = np.argmax(gain, axis=0)
    idx = (j, np.arange(len(j)))
    return np.array(
        [
            np.array(gain)[idx],
            np.array(height)[idx],
            np.array(widths)[j],
            np.array(cover)[idx],
        ]
    )


def sample(a, t, arm, **settings):
    x, y, good, _, _ = data(a, t, arm)
    return x, filters(y, good, **settings)


def search(samp, lab, z, tol=0.025, minimum=0.10):
    x, (score, height, width, frac) = samp
    loc = find_peaks(score, distance=11)[0]
    valid = loc[(abs(x[loc] / lab - 1 - z) <= tol) & (score[loc] > 0)]
    if not len(valid):
        return [np.nan] * 6 + [False]
    sel = valid[np.argsort(-score[valid])]
    j = sel[0]
    other = [k for k in sel[1:] if abs(k - j) * STEP > 1600]
    competitor = score[other[0]] / score[j] if other else 0.0
    return [
        x[j] / lab - 1,
        score[j],
        height[j],
        width[j],
        frac[j],
        competitor,
        bool(height[j] >= minimum and score[j] >= minimum * 2.25),
    ]


def survey(a, t, lines=("Ha", "Hb", "Pb", "Pa", "He", "Pg")):
    pred = forecast(float(a[f"{t}_VIS_meta"][4]))
    cache = {}
    out = {}
    for line in lines:
        results = []
        for z in pred:
            arm = arm_of(line, z)
            if arm not in cache:
                cache[arm] = sample(a, t, arm)
            results.append(
                search(
                    cache[arm], LINES[line], z, minimum=0.10 if line == "Ha" else 0.075
                )
            )
        if abs(results[0][0] - results[1][0]) < 0.008:
            for r in results:
                r[-1] = False
        out[line] = results
    return pred, out
