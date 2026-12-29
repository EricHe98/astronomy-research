"""Held-out detector tests. Operate on real Proxima wings, in native CCD pixels."""

from plates import S1, S2
from reduce import C, fits, undistort, fit
import numpy as np
import pandas as pd
from scipy.optimize import root
from scipy.ndimage import map_coordinates, shift

LTV = np.array([0, -1])
EVENTS = [("icpc04", S2), ("icpc02", S2), ("icdc02", S1), ("icpc01", S1)]


def centers(g, star):
    s = g[g.source_id == star].iloc[0]
    # Use exactly the transformation applied to the targets (fold -1).

    mat = np.array([s["coef" + str(i)] for i in range(6)]).reshape(3, 2)

    def inv(xy, z):
        return np.r_[1, (undistort(xy[None, :], LTV)[0] - 1024) / 1000] @ mat - z

    first = root(inv, np.array([s.x, s.y]), args=(np.array([s.E, s.N]),))
    second = root(inv, first.x, args=(np.array([s["le"], s.ln]),))
    assert np.linalg.norm(first.fun) < 0.001 and np.linalg.norm(second.fun) < 0.001
    pred, l = first.x, second.x
    return pred, l, mat


def stamp(a, pos, n):
    x, y = pos.round().astype(int)
    return a[y - n : y + n + 1, x - n : x + n + 1].astype(float)


def patches(data):
    stack = {}
    donors = {}
    for name, g in data.groupby("frame"):
        l = centers(g, S2)[1]
        if not np.isfinite(l).all():
            continue
        with fits.open(C / (name + "_flc.fits")) as h:
            z, e, q = [i.data for i in h[1:4]]
            r = np.rint(l)
            image, sigma, mask = [stamp(i, l, 57) for i in (z, e, q)]
            stack[name] = (
                l - r,
                image,
                sigma,
                mask.astype(int),
                h[0].header["EXPTIME"],
            )
            # Positions of real donor profiles are known before transfer.
            d = g[
                g.good
                & (g.sep > 5000)
                & (g.neighbor > 1200)
                & (g.flux.between(12000, 120000))
                & (g.q < 0.08)
            ]
            donors[name] = [
                (
                    row.source_id,
                    np.array([row.x, row.y]) % 1,
                    stamp(z, np.array([row.x, row.y]), 8),
                    row.flux,
                )
                for row in d.itertuples()
            ]
    return stack, donors


def test(data):
    stack, donors = patches(data)
    coords = np.indices((9, 9))[::-1].reshape(2, -1).T - 4
    rows = []
    for event, star in EVENTS:
        local = []
        for name, g in data[data.frame.str.startswith(event)].groupby("frame"):
            pred, l, mat = centers(g, star)
            local.append(pred - l)
        centre = np.median(local, axis=0)
        # Interpolate other visits onto this detector grid. Never warp the target itself.
        cache = {}
        for name, (frac, im, err, dq, exp) in stack.items():
            ix = np.rint(frac + centre)
            index = (57 + coords + ix).astype(int).T[::-1]
            z = im[tuple(index)]
            valid = (dq[tuple(index)] & ~(16 | 64 | 4096)) == 0
            sat = (dq[tuple(index)] & 256) > 0
            cache[name] = (ix, z, err[tuple(index)], valid, sat)
        for name, g in data.groupby("frame"):
            if name not in stack:
                continue
            frac, im, err, dq, exp = stack[name]
            actual = name[:6] == event
            ix, z, sigma, good, sat = cache[name]
            pred, l, mat = centers(g, star)
            loc = pred - l if actual else centre
            theta = loc + frac - ix
            center = np.rint(l) + ix
            unit = loc / np.linalg.norm(loc)
            core = np.max(np.abs(coords), axis=1) < 2
            saturated = sat[core].sum()
            if saturated:
                rows.append(
                    [
                        event,
                        name,
                        int(actual),
                        "masked",
                        saturated,
                        0,
                        0,
                        0,
                        0,
                        0,
                        0,
                        0,
                        0,
                    ]
                )
                continue
            ref = []
            for k, (phase, image, _, mask, ex) in stack.items():
                if k[:6] in (name[:6], event) or ex < 90:
                    continue
                pt = coords + ix - frac + phase + 57
                val = map_coordinates(image, pt.T[::-1], order=3)
                ref.append(val / ex * exp)
            template = np.median(ref, axis=0)
            # Robust throughput scale on outside of the patch.
            edge = good & (np.linalg.norm(coords - theta, axis=1) > 3.1)
            level = np.median(z[edge] / np.maximum(template[edge], 1))
            halo = template * level
            if actual:
                source = [("target", theta, np.zeros_like(z), 0)]
            else:
                source = []
                for id, phase, patch, flux in donors[name]:
                    offset = phase - np.rint(phase)
                    # Choose the nearest pixel phase and use real data at integer shifts.
                    delta = offset + np.rint(theta - offset)
                    if np.linalg.norm(delta - theta) > 0.39:
                        continue
                    raw = (patch - np.median(patch)) * (
                        (215 if star == S2 else 145) * exp / flux
                    )
                    for step in (0, 1):
                        move = unit * step * (750 / (39.6**2 * np.linalg.norm(loc)))
                        inj = shift(raw, move[::-1], order=3)[
                            tuple(
                                (8 + coords - np.rint(theta - offset))
                                .astype(int)
                                .T[::-1]
                            )
                        ]
                        source.append((id, delta, inj, step))
            if not source:
                continue
            for label, sub in [
                ("none", 0),
                ("median", halo),
                ("alternate", np.median(ref[::2], axis=0) * level),
            ]:
                obs = np.array([z - sub + u[2] for u in source])
                offsets = np.array([u[1] for u in source])
                pos, f, q, sig, bad = fit(
                    obs.reshape(-1, 9, 9),
                    np.sqrt(sigma**2 + np.maximum(obs, 0)).reshape(-1, 9, 9),
                    np.broadcast_to(good, obs.shape).reshape(-1, 9, 9),
                    np.tile(center, (len(source), 1)),
                    center + offsets,
                    LTV,
                )
                for i, (sid, delta, inj, step) in enumerate(source):
                    diff = (pos[i] - center - delta) * 39.6
                    along = diff @ unit
                    cross = diff @ np.array([-unit[1], unit[0]])
                    if actual:
                        s = g[g.source_id == star].iloc[0]
                        sky = (
                            np.r_[1, (undistort(pos[i : i + 1], LTV)[0] - 1024) / 1000]
                            @ mat
                        )
                        u = (np.array([s.E, s.N]) - np.array([s["le"], s.ln])) / s.sep
                        along = (sky - [s.E, s.N]) @ u
                        cross = (sky - [s.E, s.N]) @ np.array([-u[1], u[0]])
                    rows.append(
                        [
                            event,
                            name,
                            int(actual),
                            label,
                            0,
                            sid,
                            step,
                            along,
                            cross,
                            f[i],
                            q[i],
                            sig[i],
                            bad[i],
                        ]
                    )
    return pd.DataFrame(
        rows,
        columns="event frame actual model sat donor step along across flux q sig bad".split(),
    )


def illustration(base):
    name = "icpc04dmq"
    g = base[base.frame == name]
    point, lens, _ = centers(g, S2)
    with fits.open(C / (name + "_flc.fits")) as h:
        cut = stamp(h[1].data, lens, 23)
        masked = (stamp(h[3].data, lens, 23).astype(int) & 256) > 0
    # Log stretch for display. Retain the DQ footprint separately.
    return dict(
        image=np.log10(np.maximum(1, cut)).astype("f4"),
        masked=masked,
        locations=np.stack([lens, point]) - np.rint(lens) + 23,
    )
