"""Post hoc check on native pixels. Clip before sky registration, keeping good data
adjacent to a flagged pixel. Compare disjoint spacecraft orbits and field locations.
"""

import json
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates, maximum_filter
from scipy.optimize import least_squares

from peaks import FIELD, STEP, N, spin


def forecast_positions(k):
    return np.array(
        [[-7.459, -1.773], [-8.445, -2.007], [-8.117, -1.928]]
        if k == "may" else
        [[-9.836, -2.289], [-11.134, -2.589], [-10.699, -2.486]]
    )


def build():
    from combine import inverse, read

    meta = json.loads(Path("frames.json").read_text(encoding="utf8"))
    records = []
    limits = []
    for k in ["may", "july"]:
        for m in meta[k]:
            a, w, _ = read(m["root"])
            xy = np.array(m["center"])
            p = w.all_pix2world([xy], 0)[0]
            delta = forecast_positions(k)
            uv = w.all_world2pix(p + delta / [3600 * np.cos(np.deg2rad(p[1])), 3600], 0)
            limits.append(np.minimum(uv, np.array(a.shape)[::-1] - 1 - uv).min(axis=1))
            if k == "july":
                continue
            # Center anomalies diagnosed solely from the primary positions.
            peers = [q["center"] for q in meta["may"] if q["orbit"] == m["orbit"]]
            bad = np.linalg.norm(xy - np.median(peers, axis=0)) > 1
            bg = np.nanmedian(a)
            sigma = np.nanmedian(abs(a - bg)) * 1.4826
            raw = (a - bg) / sigma
            good = np.isfinite(raw) & (abs(raw) < 4.5)
            image = np.where(good, raw, 0)
            weight = good.astype(float)

            def f(s, image=image, weight=weight):
                return gaussian_filter(image, s) / np.maximum(
                    gaussian_filter(weight, s), 0.05
                )

            z = f(1) - f(5)
            inv = inverse(w, xy)[::-1]
            value = map_coordinates(z, inv, order=1)
            ws = map_coordinates(gaussian_filter(weight, 1), inv, order=1)
            value[ws < 0.68] = np.nan
            # Compact direct check. Keep the native pair strip and its tangent
            # plane transformation. A robust local model fits the counts there.
            center = np.array([-8.12, -1.92])
            det = w.all_world2pix(
                [p + center / [3600 * np.cos(np.deg2rad(p[1])), 3600]], 0
            )[0]
            y, x = np.mgrid[-28:29, -28:29]
            ix = round(det[0]) + x
            iy = round(det[1]) + y
            pixels = a[iy, ix]
            corners = np.array([det, det + [1, 0], det + [0, 1]])
            sky = (w.all_pix2world(corners, 0) - p) * [
                3600 * np.cos(np.deg2rad(p[1])),
                3600,
            ]
            basis = sky[1:] - sky[0]
            origin = sky[0] + (np.round(det) - det) @ basis
            records.append((m["orbit"], bad, value, pixels, origin, basis, sigma, bg))
    out = {}
    for name, arr in zip(
        ["idx", "bad", "images", "counts", "origin", "basis", "sigma", "bg"],
        zip(*records),
    ):
        out[name] = np.array(arr)
    a = out.pop("images")
    for use, name in [(~out["bad"], "maps"), (np.ones(len(a), bool), "all")]:
        maps = []
        for i in range(4) if name == "maps" else [-1]:
            v = a[use & ((out["idx"] == i) | (i == -1))]
            # A robust stack at each sky position. Reject outlying filter values.
            ok = np.isfinite(v)
            num = ok.sum(axis=0)
            z = np.nansum(np.clip(v, -0.85, 0.85), axis=0) / np.sqrt(np.maximum(1, num))
            z[num < len(v) * 0.55] = np.nan
            maps.append(z)
        out[name] = np.where(
            np.isfinite(maps), np.rint(np.array(maps) * 800), -32768
        ).astype("<i2")
    out["counts"] = out["counts"].astype("<f4")
    np.savez_compressed("native.npz", **out, limits=limits)


def data():
    with np.load("native.npz") as z:
        a = {k: z[k] for k in z}
    for k in ["maps", "all"]:
        v = a[k]
        a[k] = np.where(v == -32768, np.nan, v / 800)
    return a


def normalize(x):
    ref = x[FIELD]
    return (x - np.nanmedian(ref)) / (
        np.nanmedian(abs(ref - np.nanmedian(ref))) * 1.4826
    )


def stack(maps):
    n = np.sum(np.isfinite(maps), axis=0)
    return normalize(
        np.where(
            n >= len(maps) * 0.75,
            np.nansum(maps, axis=0) / np.sqrt(np.maximum(n, 1)),
            np.nan,
        )
    )


def bright(z, cut=4.5):
    v = np.nan_to_num(z, nan=-100)
    y, x = np.where(FIELD & (v > cut) & (v == maximum_filter(v, 7)))
    k = np.argsort(-v[y, x])
    return np.c_[-(x - N) * STEP, (y - N) * STEP, v[y, x]][k]


def value(image, pos):
    return map_coordinates(image, [[N + pos[1] / STEP], [N - pos[0] / STEP]], order=1)[
        0
    ]


def refine(a, xy, keep, width=0.040):
    # Evaluate a local straight sky plane and a test source under robust weights.
    y, x = np.mgrid[-28:29, -28:29]
    uv = (
        np.stack([x, y], axis=-1) @ a["basis"][keep, None, :, :]
        + a["origin"][keep, None, None, :]
    )
    d = uv - xy
    good = np.isfinite(a["counts"][keep]) & (np.hypot(*np.moveaxis(d, -1, 0)) < 0.29)
    z = (a["counts"][keep] - a["bg"][keep, None, None])[good]
    sig = np.broadcast_to(a["sigma"][keep, None, None], good.shape)[good]
    w = 1 / sig
    offset = d[good]
    plane = np.column_stack([np.ones(len(z)), offset / 0.1])

    def residual(p):
        dx, dy, amp = p[:3]
        model = (
            amp * np.exp(-0.5 * np.sum(((offset - [dx, dy]) / width) ** 2, axis=1))
            + plane @ p[3:]
        )
        return (z - model) * w

    lo = [-0.08, -0.08, 0, -10, -10, -10]
    fit = least_squares(
        residual,
        [0, 0, 5, 0, 0, 0],
        bounds=(lo, [0.08, 0.08, 80, 10, 10, 10]),
        loss="cauchy",
        f_scale=2.0,
    )
    null = least_squares(
        lambda p: residual(np.r_[0, 0, 0, p]), [0, 0, 0], loss="cauchy", f_scale=2.0
    )
    assert fit.success and null.success
    # Local curvature is a diagnostic only. Do not shrink the errors for
    # residual scatter below unity or treat pixels as independent visits.
    cov = np.linalg.inv(fit.jac.T @ fit.jac)
    return np.r_[
        xy + fit.x[:2], fit.x[2], null.cost - fit.cost, np.sqrt(np.diag(cov)[:2])
    ]


def crosscheck(a):
    """An explicitly retrospective cross-prediction. No orbit or fragment labels."""
    out = []
    for first in [[0, 1], [2, 3], [0, 2], [1, 3]]:
        other = [j for j in range(4) if j not in first]
        seeds = bright(stack(a["maps"][first]), 3.0)[:2]
        comp = stack(a["maps"][other])
        scores = np.array(
            [
                [value(comp, spin(p[:2], angle)) for p in seeds]
                for angle in range(0, 360, 5)
            ]
        )
        sums = np.sum(scores[1:], axis=1)
        out.append((first, seeds, scores[0], np.isfinite(sums).sum(), np.nanmax(sums)))
    return out


def axis_test(z, ax):
    # Give each ray the complete radial search. The statistic is the weaker
    # score of its best pair. A zero means no pair above the reporting floor.
    peaks = bright(z, 2.5)

    def pair(u):
        cut = abs(peaks[:, :2] @ np.array([-u[1], u[0]])) < 0.12
        r = peaks[cut, :2] @ u
        dist = np.abs(r[:, None] - r)
        ok = (r[:, None] > 0) & (r > 0) & (dist > 0.3) & (dist < 1.5)
        v = peaks[cut, 2]
        return np.max(np.minimum.outer(v, v)[ok], initial=0.0)

    return np.array([pair(spin(ax / np.linalg.norm(ax), i)) for i in range(0, 360, 5)])


def shape_test(a, axis, seeds, frames, include_bad=False):
    """Cross-predict unregistered detector counts. Seeds came from the whole field."""
    y, x = np.mgrid[-28:29, -28:29]
    uv = (
        np.stack((x, y), axis=-1) @ a["basis"][:, None, :, :]
        + a["origin"][:, None, None, :]
    )
    u = axis / np.linalg.norm(axis)
    basis = np.stack((u, [-u[1], u[0]]))
    loc = seeds @ basis.T
    center = loc.mean(0)
    d = uv @ basis.T - center
    xy = loc - center
    # Estimate a separate inclined sky on both sides of the track, independent
    # of which source model is being tested. Leave all near-trail pixels out.
    z = (a["counts"] - a["bg"][:, None, None]).astype(float)
    plane = np.concatenate([np.ones((*z.shape, 1)), d], axis=-1)
    usable = np.isfinite(z) & (abs(d[..., 0]) < 0.79)
    side = usable & (abs(d[..., 1]) > 0.25) & (abs(d[..., 1]) < 0.58)
    for i, mask in enumerate(side):
        design = plane[i][mask]
        dep = z[i][mask]
        assert len(dep) > 450
        for _ in range(3):
            par = np.linalg.lstsq(design, dep, rcond=None)[0]
            ok = abs(dep - design @ par) < 3 * a["sigma"][i]
            dep, design = dep[ok], design[ok]
        z[i] -= plane[i] @ par
    use = usable & (abs(d[..., 1]) < 0.20) & (include_bad | ~a["bad"][:, None, None])
    idx = np.where(use)[0]
    group = a["idx"][idx]
    point = d[use]
    counts = z[use]
    scale = a["sigma"][idx]
    # Scale each Gaussian to constant integrated light for a given width model.
    psf = np.array([m["shape"][0] for m in frames]) * np.sqrt(
        abs(np.linalg.det(a["basis"]))
    )
    assert len({m["sec"] for m in frames}) == 1
    width = psf[idx]
    losses = {}
    for label, source, trail in [
        ("sky", (), False),
        ("trail", (), True),
        ("inner", (0,), False),
        ("outer", (1,), False),
        ("compact", (0, 1), False),
        ("broad", (0, 1), False),
        ("inner broad", (0, 1), False),
        ("outer broad", (0, 1), False),
        ("inner + trail", (0,), True),
        ("outer + trail", (1,), True),
        ("compact + trail", (0, 1), True),
    ]:

        def residual(par, source=source, label=label, trail=trail):
            result = np.zeros(len(counts))
            if trail:
                amp, dy = par[-2:]
                par = par[:-2]
                result += (
                    amp
                    * np.exp(-0.5 * ((point[:, 1] - dy) / width) ** 2)
                    * 0.04
                    / width
                )
            for j, (amp, dx, dy) in zip(source, par.reshape(-1, 3), strict=True):
                long = (
                    np.hypot(width, 0.10)
                    if label in ("broad", ("inner broad", "outer broad")[j])
                    else width
                )
                along = (point[:, 0] - xy[j, 0] - dx) / long
                across = (point[:, 1] - xy[j, 1] - dy) / width
                result += (
                    amp
                    * np.exp(-0.5 * (along**2 + across**2))
                    * 0.04**2
                    / (long * width)
                )
            return (counts - result) / scale

        costs = []
        for test in range(4):
            train = group != test
            p = np.array([5, 0, 0] * len(source) + [1, 0] * trail)
            if p.size:
                lo = [0, -0.08, -0.08] * len(source) + [0, -0.08] * trail
                hi = [80, 0.08, 0.08] * len(source) + [80, 0.08] * trail
                fit = least_squares(
                    lambda p, f=residual, t=train: f(p)[t],
                    p,
                    bounds=(lo, hi),
                    loss="cauchy",
                    f_scale=2.0,
                )
                assert fit.success
                p = fit.x
            costs.append(2 * np.log1p((residual(p)[~train] / 2) ** 2).sum())
        losses[label] = np.array(costs)
    return {k: v - losses["compact"] for k, v in losses.items()}


if __name__ == "__main__":
    build()
