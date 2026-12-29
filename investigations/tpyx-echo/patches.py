"""Aperture reconstruction and positional checks. Angles use west-positive x."""

import warnings
import numpy as np
from scipy.ndimage import map_coordinates, center_of_mass, gaussian_filter
from scipy.optimize import minimize
from matplotlib.path import Path as Polygon
from hubble import C, VISITS
from forecast import REGION, ANGLE, XY

s = 0.03962
y, x = np.indices((501, 501)) - 250
r = np.hypot(x, y) * s
phi = np.degrees(np.arctan2(y, x))


def obs(k):
    z = np.load(C / f"stamp{k}.npz")
    a = np.nan_to_num(z["im"]).astype(float)
    c = np.array(center_of_mass(np.maximum(a - 0.40 * a.max(), 0)))
    if k == "12":
        c = z["pos"][::-1]
    # symmetry at large radii
    y1, x1 = np.where((r > 2.5) & (r < 7.5) & (x > 0))
    v = np.arcsinh(a / np.median(a[(r > 4) & (r < 6)]))

    def loss(q):
        t, u = q[:, None] + np.array([y1, x1]) - 250
        w, b = q[:, None] - np.array([y1, x1]) + 250
        d = map_coordinates(v, [t, u], order=1) - map_coordinates(v, [w, b], order=1)
        return np.mean(np.minimum(d**2, 2))

    if "n" not in k:
        c = minimize(loss, c, method="Powell", bounds=[(v - 2, v + 2) for v in c]).x
    return a, c, z["pa"].item()


V = []


def rot(i, angle):
    a, c, pa = V[i]
    ang = np.radians(phi + pa - angle)
    return map_coordinates(
        a, [r / s * np.sin(ang) + c[0], r / s * np.cos(ang) + c[1]], order=1
    )


def remrad(a):
    ir = np.rint(r / s).astype(int)
    med = np.array([np.median(a[ir == i]) for i in range(ir.max() + 1)])
    return a - med[ir]


def residual(i):
    pa = V[i][2]
    if i >= 10:
        return rot(i, pa)
    cur = gaussian_filter(remrad(rot(i, pa)), 0.9)
    m = (r > 3) & (r < 6.5)
    P = np.percentile(cur[m], 95)
    refs = []
    for j in range(10):
        if j == i:
            continue
        if j == 0 and i != 0:
            continue
        # remove sky-locked outliers and align pupil
        ref = gaussian_filter(remrad(rot(j, pa)), 0.9)
        refs.append(ref / np.percentile(ref[m], 95) * P)
    ref = np.median(refs, axis=0)

    # fit amplitude to diffuse wings only
    def factor(mask):
        p1 = ref[mask]
        p2 = cur[mask]
        return np.median(p2 / p1)

    a = factor(m & (ref > 0.4 * P) & (ref < 3 * P))
    v = cur - a * ref
    threshold = np.nanpercentile(np.abs(v[m]), 75)
    bad = (ref > 4 * P) | (cur > 6 * P) | (np.abs(v) > threshold * 6)
    # spike / bleed crossing
    bias = gaussian_filter(bad * 1.0, 2)
    out = np.where(bias > 0.25, np.nan, v)
    return out


POLY = [
    [
        (990, 802),
        (1010, 783),
        (1033, 771),
        (1072, 771),
        (1087, 757),
        (1096, 757),
        (1105, 767),
        (1086, 780),
        (1071, 806),
        (1000, 815),
    ],
    [
        (1052, 1107),
        (1054, 1081),
        (1064, 1069),
        (1082, 1061),
        (1126, 1061),
        (1145, 1068),
        (1154, 1081),
        (1156, 1106),
        (1126, 1111),
        (1122, 1096),
        (1111, 1090),
        (1095, 1090),
        (1084, 1098),
        (1081, 1110),
    ],
    [(1033, 771), (1046, 757), (1087, 757), (1072, 771)],
    [
        (1081, 1122),
        (1082, 1104),
        (1086, 1095),
        (1094, 1090),
        (1109, 1090),
        (1122, 1095),
        (1126, 1105),
        (1126, 1123),
    ],
    [
        (1097, 829),
        (1097, 807),
        (1110, 789),
        (1133, 791),
        (1170, 803),
        (1170, 826),
        (1143, 826),
        (1128, 838),
        (1119, 832),
    ],
    [
        (1184, 895),
        (1204, 895),
        (1204, 961),
        (1193, 973),
        (1180, 972),
        (1191, 951),
        (1192, 919),
    ],
]
S = 0.03962


def masks():
    # West, north from panel center. Nominal figure scale from the six reported radii.
    for poly in POLY:
        xx, yy = np.array(poly).T
        x, y = np.meshgrid(
            np.arange(xx.min(), xx.max() + 1), np.arange(yy.min(), yy.max() + 1)
        )
        mask = Polygon(poly).contains_points(np.c_[x.ravel(), y.ravel()])
        yield np.vstack([x.ravel()[mask] - 1092, 929 - y.ravel()[mask]]) / 31.5


def phot(ims, theta=0):
    th = np.radians(theta)
    R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
    out = []
    for i, p in enumerate(masks()):
        x, y = R @ p
        idx = [1, 2] if i < 2 else [3, 4, 5]

        def measure(ind):
            u = ims[ind][
                :, np.rint(y / S + 250).astype(int), np.rint(x / S + 250).astype(int)
            ]
            return np.nanmean(u, axis=0)

        import warnings

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            q = measure(idx) - measure([6, 7, 8, 9])
        w = np.maximum(np.nan_to_num(q), 0)
        xy = (
            np.average([x, y], axis=1, weights=w)
            if w.sum()
            else np.array([x.mean(), y.mean()])
        )
        out.append(
            [
                *xy,
                np.linalg.norm(xy),
                np.degrees(np.arctan2(xy[0], xy[1])),
                np.nanmean(q),
                np.isfinite(q).mean(),
            ]
        )
    return np.array(out)


def build():
    V[:] = [obs(k) for k in VISITS]
    imgs = np.array([residual(i) for i in range(12)])
    np.save(C / "hres.npy", imgs)
    return imgs


def calibrate(ims):
    # Inject moving illumination into real visit images before the wing subtraction.
    # West/north, angles offset from target positions. Avoid reusing the mask shape.
    checks = []
    base = [obs(k) for k in VISITS]
    for dtheta in [60, 120, 180, 240, 300]:
        th = np.radians(dtheta)
        R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
        V[:] = [(a.copy(), c, p) for a, c, p in base]
        for j, (a, c, p) in enumerate(V):
            if j == 0 or j > 5:
                continue
            for idx in ([0, 1] if j <= 2 else [2, 3, 4, 5]):
                cx, cy = R @ XY[idx]
                dx = (x + 250 - c[1]) * S - cx
                dy = (y + 250 - c[0]) * S - cy
                rad = np.hypot(cx, cy)
                u = (cx * dx + cy * dy) / rad
                v = (cy * dx - cx * dy) / rad
                a += 0.006 * np.exp(-0.5 * ((u / 0.18) ** 2 + (v / 0.53) ** 2))
        shifted = np.array([residual(i) if i else ims[0] for i in range(10)])
        test = phot(shifted, dtheta)
        plain = phot(ims, dtheta)
        checks.append(
            np.c_[
                test[:, 4],
                np.linalg.norm(test[:, :2] - XY @ R.T, axis=1),
                test[:, 4] - plain[:, 4],
            ]
        )
    return np.array(checks)


def association(ims):
    # Diagnostic only. Narrow-band line image has strong velocity-dependent selection.
    assoc = []
    m = ims[11]
    k = np.arange(0, 360, 5)
    th = np.radians(k)
    for j, (wx, ny) in enumerate(XY):
        vals = []
        for t in th:
            dx = x * S - (wx * np.cos(t) - ny * np.sin(t)) * 1.016
            dy = y * S - (wx * np.sin(t) + ny * np.cos(t)) * 1.016
            vals.append(np.nanmean(m[np.hypot(dx, dy) < 0.6]))
        assoc.append(vals)
    return np.array(assoc)
