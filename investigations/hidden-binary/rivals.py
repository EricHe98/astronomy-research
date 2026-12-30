"""Conditional diagnostics at the measured track, separate from the locked search."""

import numpy as np
from reduce import BANDS, makebank
from spectra import V, CK, common, surface, prepare, ccf
from calibrate import unpack
from tracks import fit, signal, profile, peak, interp


def surface_ratio(t, lo, hi):
    a = []
    for temp, g in [(t, 4.5), (6200, 3.5)]:
        x, f = surface(temp, g)
        a.append(np.mean(f[(x > CK * np.log(lo)) & (x < CK * np.log(hi))]))
    return a[0] / a[1]


def at(bank, v):
    i, r = interp(v)
    return (1 - r[:, None]) * bank[i] + r[:, None] * bank[i + 1]


def projected(grid, pixels, va, lsf):
    ref = makebank(grid, 6200, 34, lsf, np.rint(va) + np.array([-5.0, 0.0, 5.0]), 3.5)
    broad = makebank(grid, 6200, 40, lsf, np.rint(va) + np.array([0.0]), 3.5)
    fac = np.sqrt(pixels)
    q = np.linalg.qr(
        np.vstack([np.ones(len(grid)), ref, broad]).T * fac[:, None], mode="reduced"
    )[0]

    def proj(a):
        r = a * fac
        return r - (r @ q) @ q.T

    return proj


def diagnostics(inst):
    ir = inst == "APOGEE"
    m, x, y, w = prepare("4", inst)
    ls = 5.7 if ir else 1.35
    u = signal(m[:, 0])
    with np.load(inst.lower() + ".npz") as d:
        _, packs = unpack(d, "base")
        k, b, z, f = fit(packs, u)
        v = b + k * u
        pri = d["primary"]
        out = {}
        for j, (lo, hi) in enumerate(BANDS[inst]):
            g, y0, ew, pix = common(x, y, w, lo, hi)
            va = peak(V, np.average(pri[j], axis=0, weights=ew))
            project = projected(g, pix, va, ls)
            bank = makebank(g, 4800, 10, ls)
            moving = at(bank, v)
            # Recompute the broad component velocity before & after subtraction.
            af = profile([packs[j]], v)[1]
            cross = np.array([ccf(g, q, pix, 6200, 3.5, 34, ls) for q in moving])
            shift = cross[:, 0] / np.sqrt(cross[:, 1])
            out[f"a{j}"] = np.array(
                [
                    peak(V, row) if wt > 0 else np.nan
                    for row, wt in zip(pri[j] - af * shift, ew)
                ]
            )
            # Compare added cool light with a cool patch
            # replacing a hotter photospheric element. Same projected track,
            # same smearing, and one positive area per band for the latter.
            surface_light = surface_ratio(4800, lo, hi)
            hot = at(makebank(g, 6200, 10, ls, g=3.5), v)
            # Joint normal equations including both shifted spectra.
            bmat = np.array([project(q) for q in (y0, moving, hot)])
            bmat -= np.average(bmat, axis=1, weights=ew)[:, None, :]
            mat = (bmat * np.sqrt(ew)[None, :, None]).reshape(3, -1)
            out[f"gram{j}"] = mat @ mat.T
            out[f"ratio{j}"] = surface_light
        np.savez(inst.lower() + "-rivals.npz", **out)


def third(inst="APOGEE"):
    """Search for C after a per-band subtraction of the fitted B lines.
    Exploratory only. Hold B fixed when scrambling the C clock.
    """
    from reduce import compress
    from calibrate import pack

    m, x, y, w = prepare("4", inst)
    u = signal(m[:, 0])
    with np.load(inst.lower() + ".npz") as d:
        _, p = unpack(d, "base")
        k, b, z, f = fit(p, u)
        v = b + k * u
        a = []
        for j, (lo, hi) in enumerate(BANDS[inst]):
            g, values, e, s = common(x, y, w, lo, hi)
            va = peak(V, np.average(d["primary"][j], axis=0, weights=e))
            scale = profile([p[j]], v)[1]
            res = values - scale * at(makebank(g, 4800, 10, 5.7), v)
            a.append(compress(g, res, e, s, 3300, 3, True, va=va))
        out = {}
        pack(out, "c", m, a, None)
        np.savez_compressed("opposite.npz", **out)


def opposite(m, p, gamma):
    from tracks import signal, profile, VEL

    rng = np.random.default_rng(377873569)
    u = signal(m[:, 0])
    kc = np.arange(80.0, 121.0)
    kc = kc[kc <= VEL[-1] - abs(gamma)]
    us = np.array([u] + [rng.permutation(u) for _ in range(999)])
    z = []
    f = []
    for h in np.array_split(us, 40):
        score, scale = profile(p, gamma - kc[None, :, None] * h[:, None, :])
        z.extend(score)
        f.extend(scale)
    z, f = map(np.asarray, (z, f))
    j = z[0].argmax()
    return (
        kc[j],
        z[0, j],
        f[0, j],
        sum(z[1:].max(axis=1) >= z[0, j]),
        np.percentile(f[1:].max(axis=1), 95),
    )
