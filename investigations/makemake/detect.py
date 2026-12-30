"""Find independent peaks without supplying predicted positions."""

import numpy as np
from scipy.ndimage import gaussian_filter, maximum_filter, map_coordinates
from scipy.optimize import least_squares
from cutouts import R, X, Y, align, stack, groups, visit

rho = np.hypot(X, Y)


def residual(star, refs, mode="library", exposure=40):
    ref = np.median(np.stack(refs), axis=0)
    if exposure > 40:
        # Exclude the central saturated columns before fitting focus.
        # The 725 s discovery frames have long vertical bleed trails.
        bad = (abs(X) <= 2.5) & (abs(Y) <= (11 if exposure > 200 else 4))
        star = np.where(bad, ref, star)
    signal = star - ref
    if mode == "rotate":
        signal = star - star[::-1, ::-1]
    if mode == "library":
        # Compensate for slowly varying focus. Fit differences to the other
        # visits in a common weighted detector frame, protecting unusual pixels.
        mask = (rho >= 3.0) & (rho < 25) & np.isfinite(star)
        scale = np.sqrt(np.maximum(ref, 0.25))
        cols = [ref, *[z - ref for z in refs]]
        mat = np.stack(cols, axis=-1)
        inside = (mat / scale[:, :, None])[mask]
        b = (signal / scale)[mask]
        reg = np.eye(len(cols)) * 0.75
        for _ in range(3):
            x = np.linalg.solve(inside.T @ inside + reg, inside.T @ b)
            keep = abs(b - inside @ x) < 0.6
            b = b[keep]
            inside = inside[keep]
        signal = signal - mat @ x
    return signal


def snmap(s):
    # A compact spatial filter. Estimate noise at matching distances,
    # keeping both positive and negative residuals in the empirical scale.
    h = gaussian_filter(s, 0.8) - gaussian_filter(s, 2.3)
    noise = []
    for j in range(2, 27):
        z = h[(abs(rho - j) < (1 if j < 7 else 1.5))]
        noise.append(np.percentile(np.abs(z), 68.27))
    sig = np.interp(rho, np.arange(2, 27), noise)
    return h / np.maximum(sig, 0.007)


def peaks(a):
    y, x = np.where((a == maximum_filter(a, 5)) & (rho >= 2.55) & (rho <= 22.6))
    return np.array(
        [[x[k] - R, y[k] - R, a[y[k], x[k]]] for k in np.argsort(a[y, x])[::-1]]
    )


def centroid(s, x, y, free=True):
    k = np.hypot(X - x, Y - y) < 3.2
    a = s[k]
    u = X[k] - x
    v = Y[k] - y

    def residual(w):
        du, dv, amp, sky, px, py, t = w
        return (
            amp * np.exp(-0.5 * ((u - du) ** 2 + (v - dv) ** 2) / t**2)
            + sky
            + px * u
            + py * v
            - a
        )

    p = least_squares(
        residual,
        [0.0, 0.0, np.ptp(a), np.median(a), 0, 0, 0.86],
        bounds=(
            [-1.3, -1.3, 0, -np.inf, -np.inf, -np.inf, 0.55 if free else 0.859],
            [1.3, 1.3, np.inf, np.inf, np.inf, np.inf, 1.5 if free else 0.861],
        ),
        loss="soft_l1",
        f_scale=max(0.05, np.ptp(a) / 10),
    )
    if not p.success:
        return np.full(4, np.nan)
    return np.r_[p.x[:2] + [x, y], p.x[2], p.x[6]]


def sets(q):
    return groups([r for r in q if r["filters"] == "F350LP" and r["t_exptime"] >= 40])


def pack(q):
    out = {}
    for k, v in sets(q).items():
        assert len(v) == (6 if k.startswith("icoh") else 12)
        out[k] = np.array([stack(b) for b in (v, v[::2], v[1::2])], dtype="f4")
        out[k + "_w"] = np.mean([a["mat"] for a in v], 0)
        out[k + "_exp"] = v[0]["t_exptime"]
        out[k + "_time"] = np.array([a["t"] for a in v])
    return out


def visits(d):
    return [k for k in d if "_" not in k]


def library(d, k):
    return [d[t][0].astype(float) for t in visits(d) if d[t + "_exp"] == 40 and t != k]


def scan(block, refs, ex, mode="library"):
    layers = [residual(a.astype(float), refs, mode, ex) for a in block]
    m = np.array([snmap(x) for x in layers])
    return layers, m, peaks(m[0])


def assess(layers, m, peak):
    x, y, w = peak
    sn = m[:, int(y) + R, int(x) + R]
    pts = np.array([centroid(a, x, y) for a in layers])
    diff = np.linalg.norm(pts[1, :2] - pts[2, :2])
    ok = w >= 6 and min(sn[1:]) >= 3 and diff <= 0.8 and 0.55 <= pts[0, 3] < 1.4
    return bool(ok), pts, sn, diff


def positions(d, mode="library", verbose=False):
    result = {}
    for k in visits(d):
        refs = library(d, k)
        layers, m, p = scan(d[k], refs, d[k + "_exp"], mode)
        ok, pts, sn, diff = assess(layers, m, p[0])
        xy = d[k + "_w"] @ pts[0, :2]
        if verbose:
            print(
                k,
                ok,
                sn.round(1),
                round(diff, 2),
                xy.round(2),
                pts[0].round(2),
                "second",
                p[1, 2].round(1),
            )
        result[k] = (ok, xy, sn, diff, pts, p)
    return result


if __name__ == "__main__":
    from cutouts import available

    q = available("early") + available("reserve")
    assert len(q) == 260
    data = pack(q)
    assert len(visits(data)) == 17
    np.savez_compressed("hst.npz", **data)
