"""Retrospective line-profile stress tests. No changes to the registered fit."""

import numpy as np
from jet import C_KMS, GAMMA, BETA, LINES, data, forecast, filters, search
from optical import dates
from scipy.optimize import least_squares
from scipy.ndimage import gaussian_filter1d
import warnings

NIGHTS = [58251, 58289, 58290]
# Upper and lower fitting limits are broad, local intervals in observed nm.
# Exclude stationary Brackett emission near 1641/1681 nm, He I near 706,
# broad telluric troughs and the interstellar bands near 578 and 580.
WINDOWS = [
    [("Ha", 630, 648), ("Ha", 708.3, 722), ("Pb", 1230, 1269), ("Pa", 2010, 2053)],
    [("Ha", 570, 585), ("Ha", 779, 799), ("Pa", 1645, 1675), ("Pa", 2225, 2285)],
]


def packet(a, t, j, expand=False):
    line, lo, hi = WINDOWS[int(t != 58251)][j]
    arm = "VIS" if j < 2 else "NIR"
    x, y, g, b, e = data(a, t, arm)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        comparison = np.nanmedian(
            [data(a, i, arm)[1] for i in dates(a) if i >= 58000 and abs(i - t) > 5],
            axis=0,
        )
    if expand:
        lo, hi = (
            [(626, 650), (703, 726), (1227, 1276), (2000, 2078)]
            if t == 58251
            else [(566, 589), (775, 805), (1627, 1686), (2204, 2290)]
        )[j]
        for center in [1640.7, 1680.7]:
            g &= abs(x / center - 1) > 0.0026
    region = (x > lo) & (x < hi)
    xx = x[region]
    v = C_KMS * (xx / LINES[line] - 1)
    valid = (
        g[region] & np.isfinite(comparison[region]) & ~((xx > 579.45) & (xx < 579.95))
    )
    return v, y[region], comparison[region], valid, xx, b[region]


def location(pack, method="normal", remove=False):
    v, y, ref, g, x, b = pack
    if remove:
        y = y - ref
    if method == "raw":
        y = (y + 1) * b / np.nanmedian(b) - 1
    ok = g.copy()
    u = (v - v.mean()) / np.ptp(v)
    peak = np.argmax(np.where(ok, gaussian_filter1d(np.nan_to_num(y), 2), -1e5))
    if method == "peak":
        return v[peak]
    flat = method == "flat"

    def residual(p):
        amp, loc, width, c = p[:4]
        m = 0 if flat else p[4]
        z = (v[ok] - loc) / width
        signal = 1 / (1 + 0.65 * z * z) if method == "wings" else np.exp(-0.5 * z * z)
        return amp * signal + c + m * u[ok] - y[ok]

    n = 4 if flat else 5
    sol = least_squares(
        residual,
        [max(y[peak], 0.01), v[peak], 750, 0, 0][:n],
        bounds=([0, v.min(), 250, -0.6, -1][:n], [10, v.max(), 1800, 0.6, 1][:n]),
        loss="soft_l1",
        f_scale=0.04,
        x_scale="jac",
    )
    assert sol.success
    return sol.x[1]


def speeds(d):
    return np.sqrt(1 - (GAMMA + np.asarray(d) / C_KMS) ** -2)


def profiles(a):
    packs = [[packet(a, t, j) for j in range(4)] for t in NIGHTS]
    stats = {}
    for k in ["normal", "raw", "peak", "flat", "wings"]:
        for remove in [False, True]:
            v = np.array(
                [[location(pack, k, remove) for pack in night] for night in packs]
            )
            gamma = v.reshape(3, 2, 2).mean(axis=2) - C_KMS * (GAMMA - 1)
            stats[k, remove] = gamma
            shift = gamma[1:].mean(axis=0) - gamma[0]
            print(
                k,
                remove,
                gamma.round().astype(int).ravel(),
                shift.round().astype(int),
                speeds(gamma).round(4).ravel(),
            )
            if k == "normal" and not remove:
                print("z", (v / C_KMS).round(6))
    return packs, stats


def outer(a, t):
    # Wider independent searches, chosen retrospectively. Mask the Brackett
    # series on the blue side of Pa alpha. Don't use a measured optical z.
    p = forecast(float(a[f"{t}_VIS_meta"][4]))
    x, y, g, _, _ = data(a, t, "NIR")
    for center in [
        1640.7,
        1680.7,
        1736.7,
        1817,
        1588,
        1611.4,
        1555.6,
        1570.1,
        1534.2,
        1543.9,
        1526,
    ]:
        g &= abs(x / center - 1) > 0.0026
    s = x, filters(y, g)
    lower = "Pb" if p[0] > -0.084 else "Pa"
    return [
        search(s, LINES[line], z, 0.050, 0.075) for line, z in zip([lower, "Pa"], p)
    ]


def broad(a):
    from transfer import measured, diff

    d = [t for t in dates(a) if t >= 58000]
    ledger = []
    for t in d:
        ha, _ = measured(a, t, True)
        ir = outer(a, t)
        ledger.append(
            [
                t,
                int(all(h[-1] for h in ha)),
                *[i[0] for i in ha + ir],
                *[int(i[-1]) for i in ir],
                diff(ha),
                diff(ir),
            ]
        )
    ar = np.array(ledger)
    z = ar[:, 2:4]
    r = ar[:, 4:6]
    eligible = ar[:, 1].astype(bool)
    near = (np.abs(z - r) * C_KMS / (1 + z) <= 1200) & (ar[:, 6:8] == 1)
    print(
        "Wide search, matched sides, pairs",
        near.sum(),
        near.all(axis=1).sum(),
        len(near),
    )
    for i in np.flatnonzero(eligible):
        print(
            int(ar[i, 0]),
            "opt and IR",
            ar[i, 2:6].round(5),
            "mean offsets",
            ar[i, -2:].round().astype(int),
        )
    # Off-date spectra in other campaign blocks, not independent trials.
    blocks = np.cumsum(np.r_[True, np.diff(d) > 2])
    pair = eligible[:, None] & (blocks[:, None] != blocks)
    matches = (
        abs(z[:, None, :] - r[None, :, :]) * C_KMS / (1 + z[:, None, :]) <= 1200
    ) & (ar[None, :, 6:8] == 1)
    print("date swaps both matched", matches.all(axis=2)[pair].sum(), "of", pair.sum())
    return ar


def overlap(packs, arm=0):
    # What fraction of mirrored, normalized H alpha profiles could be shared?
    # Quantify overlap of the observed line cores only, never extrapolate tails.
    D = np.arange(-10000, 10001, 25)
    vgrid = np.arange(-10000, 10001, 40)
    allrows = []
    for night in packs:
        pair = night[2 * arm : 2 * arm + 2]
        centers = np.array([location(q) for q in pair])
        v0 = (centers[1] - centers[0]) / 2
        rows = []
        for method in [
            "flat",
            "comparison",
            "offset",
            "contrast",
            "smoothed",
            "zero gaps",
            "deboost",
        ]:
            values = []
            for j, (v, y, ref, g, x, b) in enumerate(pair):
                v = v[g] - (GAMMA - 1) * C_KMS
                y = (y - ref if method == "comparison" else y)[g]
                if method == "offset":
                    y -= 0.03
                if method == "contrast":
                    y += 0.03
                v = v - (-1) ** (j + 1) * v0
                # zero beyond measured support, interpolate across interior DIBs.
                w = np.maximum(0, np.interp(vgrid, v, y, left=0, right=0))
                ii = np.searchsorted(v, vgrid).clip(1, len(v) - 1)
                w[v[ii] - v[ii - 1] > 1200] = 0
                if method == "smoothed":
                    w = gaussian_filter1d(w, 500 / 40)
                if method == "zero gaps":
                    q = np.searchsorted(v, vgrid).clip(1, len(v) - 1)
                    w[v[q] - v[q - 1] > 200] = 0
                if method == "deboost":
                    w *= (GAMMA + (vgrid + (-1) ** (j + 1) * v0) / C_KMS) ** 4
                values.append(w / w.sum())
            fractions = np.array(
                [
                    np.minimum(
                        values[0],
                        np.interp(2 * d - vgrid, vgrid, values[1], left=0, right=0),
                    ).sum()
                    for d in D
                ]
            )
            rows.append(fractions)
        allrows.append(rows)
    allrows = np.array(allrows)
    print(
        "per night: fixed overlap, free overlap, preferred shift",
        allrows[:, 0, D == 0].ravel().round(3),
        allrows[:, 0].max(axis=1).round(3),
        D[allrows[:, 0].argmax(axis=1)],
    )
    return D, allrows


def mismatch(packs):
    for night in packs:
        s = np.array([location(q) for q in night[:2]]) / C_KMS
        mu = (1 + s - GAMMA) / (GAMMA * BETA)
        angles = np.rad2deg(np.arccos(mu * [-1, 1]))
        # max change from smooth precession only at 2 and 8.2 mas physical radii
        lag = 2 * np.mean(abs(mu)) * np.array([2, 8.2]) * 5.5 * 499.005 / 86400
        print(
            "required inclinations (deg)",
            angles.round(2),
            "difference",
            np.diff(angles).round(2),
            "lags (d)",
            lag.round(3),
            "smooth angle swing upper scale",
            (lag * 360 / 162.375 * np.sin(np.deg2rad(20.92))).round(2),
        )
