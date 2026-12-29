"""Retrospective geometry, independent of velocities. Positive depth is away."""

import numpy as np
from scipy.spatial import ConvexHull
from scipy.optimize import brentq
from forecast import XY, DELAY, LOW, HIGH, C_AU_D, ANGLE, AU_YR
from patches import POLY


def distance(data):
    p = float(data["parallax"])
    return 1000 / (p - float(data["tentative_parallax_bias"])), 1000 / p


def lag(d, r, v, g=0, a=145):
    z = (v - g) * a / AU_YR
    return (np.hypot(z, d * r) + z) / C_AU_D


def rays(d, xy=XY, delay=DELAY):
    p = d * xy
    h = delay * C_AU_D
    z = (h * h - (p * p).sum(-1)) / (2 * h)
    return np.column_stack((p, z))


def unit(p):
    return p / np.linalg.norm(p, axis=1)[:, None]


def slab(p):
    """min over unit plane normals n of max_i |p_i dot n| is the inradius
    of the convex hull of +-p about zero (the minimum support function)."""
    h = ConvexHull(np.r_[p, -p])
    v = h.equations[np.argmin(-h.equations[:, 3]), :3]
    if v[2] < 0:
        v = -v
    return np.max(abs(p @ v)), v


def boundingcaps(d, pad=0.2, dx=0):
    # Map a sky disc to a cap under inverse stereographic projection.
    # With s=D/(ct), image cap satisfies
    # (1-nz)-2*s*(xy.nxy)+s**2*(R**2-a**2)*(1+nz)<=0.
    # Use one enclosing q-disc about nominal q
    # bounding all D,delay,position perturbations simultaneously.
    f = d / (DELAY * C_AU_D)
    lo = (d - dx) / ((DELAY + HIGH) * C_AU_D)
    hi = (d + dx) / ((DELAY - LOW) * C_AU_D)
    q = XY * f[:, None]
    b = np.maximum(
        np.linalg.norm(XY, axis=1) * (f - lo) + lo * pad,
        np.linalg.norm(XY, axis=1) * (hi - f) + hi * pad,
    )
    g = (q * q).sum(-1) - b * b
    p = np.c_[2 * q, 1 - g]
    alpha = np.arccos(np.clip((1 + g) / np.linalg.norm(p, axis=1), -1, 1))
    return unit(p), alpha


def test(d, pad=0.2, dx=0, idx=slice(None)):
    u, a = boundingcaps(d, pad, dx)
    u = u[idx]
    a = a[idx]

    def f(t):
        return slab(u / np.sin(np.minimum(np.pi / 2, t + a[:, None])))[0] - 1

    return np.degrees(brentq(f, 0, 1.0)) if f(0) > 0 else 0.0


def minwidth(lo, hi, pad, idx=slice(None), step=20):
    b = np.linspace(lo, hi, int(np.ceil((hi - lo) / step)) + 1)
    return min(test((x + y) / 2, pad, (y - x) / 2, idx) for x, y in zip(b, b[1:]))


# Analytic range of the dot product over a rectangular sky PA / polar angle domain.
def extent(j, inflate=0.0, full=True):
    p = (np.asarray(POLY[j]) - [1092, 929]) * [1, -1] / 31.5
    c = np.arctan2(*XY[j])
    da = (np.arctan2(*p.T) - c + np.pi) % (2 * np.pi) - np.pi
    dp = np.roll(p, -1, axis=0) - p
    close = (
        p
        + np.clip(-np.sum(p * dp, axis=1) / np.sum(dp * dp, axis=1), 0, 1)[:, None] * dp
    )
    rmin = np.min(np.linalg.norm(close, axis=1))
    rmax = np.max(np.linalg.norm(p, axis=1))
    if not full:
        rmin = rmax = ANGLE[j]
        da = np.array([0.0])
    delta = np.arcsin(inflate / rmin)
    return (
        rmin - inflate,
        rmax + inflate,
        c + (da.min() + da.max()) * 0.5,
        (da.max() - da.min()) * 0.5 + delta,
    )


def safe(lo, hi, inflate=0.0, step=1.0, inc=90, full=True, sel=range(6), shift=0):
    # All intervening distances within [lo, hi] and times within published windows,
    # independently per site for a conservative bound.
    a = np.radians(np.arange(0, 360, step))[None, :]
    i = np.radians(np.arange(0, inc + 0.00001, step))[:, None]
    si, ci = np.sin(i), np.cos(i)
    needs = np.zeros((len(i), a.size))
    for j in sel:
        rmin, rmax, c, w = extent(j, inflate, full)
        b0 = 2 * np.arctan(rmin * lo / (C_AU_D * (DELAY[j] + HIGH[j] + shift)))
        b1 = 2 * np.arctan(rmax * hi / (C_AU_D * (DELAY[j] - LOW[j] - shift)))

        def f(b, u):
            return u * np.sin(b) + ci * np.cos(b)

        sep = abs((a - c + np.pi) % (2 * np.pi) - np.pi)
        u = si * np.cos(np.minimum(np.pi, sep + w))
        v = si * np.cos(np.maximum(0, sep - w))
        # min positive occurs at endpoints, max negative likewise for 0 < b < pi.
        small = np.minimum(f(b0, u), f(b1, u))
        large = np.maximum(f(b0, v), f(b1, v))
        needs = np.maximum(needs, np.maximum(small, -large))
    k, l = np.unravel_index(needs.argmin(), needs.shape)
    return (
        max(np.degrees(np.arcsin(needs[k, l])) - step, 0),
        i[k, 0] * 180 / np.pi,
        a[0, l] * 180 / np.pi,
    )


def width(d, xy=XY, dt=DELAY):
    return np.degrees(np.arcsin(slab(unit(rays(d, xy, dt)))[0]))


def lag_relax(d, xy=XY, idx=slice(None)):
    """At fixed projected centers, find the smallest extra delay allowance
    that puts all points exactly on a plane z = ax+by through the binary."""
    from scipy.optimize import linprog

    def solve(t):
        sky = xy[idx] * d
        zlo = rays(d, xy, DELAY - LOW - t)[idx, 2]
        zhi = rays(d, xy, DELAY + HIGH + t)[idx, 2]
        sol = linprog(
            [0.0, 0.0],
            A_ub=np.vstack([sky, -sky]),
            b_ub=np.r_[zhi, -zlo],
            bounds=[(None, None)] * 2,
            method="highs",
        )
        if sol.status not in (0, 2):
            raise RuntimeError(sol.message)
        return sol

    lo = 0.0
    hi = 100.0
    assert solve(hi).success
    for _ in range(28):
        mid = (hi + lo) / 2
        if solve(mid).success:
            hi = mid
        else:
            lo = mid
    plane = solve(hi).x
    depth = xy @ plane * d
    predicted = (np.hypot(np.linalg.norm(xy, axis=1) * d, depth) + depth) / C_AU_D
    return hi, predicted


def free_midplane(r):
    # The width in direction n is max_(i,j) n.(r_i-r_j).
    width, axis = slab((r[:, None, :] - r[None, :, :]).reshape(-1, 3))
    depths = r @ axis
    return width / 2, abs((depths.max() + depths.min()) / 2), axis


def known_shape():
    # Exact tilted expanding ring test. The real six clouds are not assumed circular.
    phase = np.arange(8) * np.pi / 4
    inc = np.radians(38)
    pos = (
        16000
        * np.c_[np.cos(phase) * np.cos(inc), np.sin(phase), np.cos(phase) * np.sin(inc)]
    )
    t = (np.linalg.norm(pos, axis=1) + pos[:, 2]) / C_AU_D
    trial = rays(2600, pos[:, :2] / 2600, t)
    np.testing.assert_allclose(trial, pos, atol=1e-8)
    # Test both a foreground patch and a background patch.
    assert t[0] > t[4] and np.linalg.svd(trial)[1][-1] < 1e-7


def test_geometry(data):
    known_shape()
    d, raw = distance(data)
    print("Gaia tentative, raw pc", round(d, 2), round(raw, 2))
    assert abs(d - 2601.3) < 1 and abs(raw - 3058) < 1
    print(
        "minimum distance for z <= 0 at shortest delays with mask + 0.2 arcsec",
        np.round((DELAY - LOW) * C_AU_D / [extent(j, 0.2)[1] for j in range(6)]),
    )
    for dd in [d, raw, 3550, 4800]:
        u = rays(dd)
        extra, model = lag_relax(dd)
        print(
            "minimum extra days for exact plane",
            round(extra, 2),
            "delays",
            model.round(1),
            "strong three",
            round(lag_relax(dd, idx=[0, 4, 5])[0], 2),
        )
        print(
            "off-centre slab half-width and displacement (au)",
            np.round(free_midplane(u)[:2]),
        )
        span, n = slab(unit(u))
        print(
            "pc",
            round(dd),
            "away (au)",
            np.rint(u[:, 2]),
            "half-opening deg",
            round(width(dd), 2),
            "inclination",
            round(np.degrees(np.arccos(n[2])), 1),
            "independent slab half-width au",
            round(slab(u)[0]),
        )
        assert np.allclose(
            lag(dd, np.linalg.norm(XY, axis=1), u[:, 2] * AU_YR / 145), DELAY
        )
        # Independent minimization by testing planes set by triples of active signed constraints.
        from itertools import combinations, product

        p = unit(u)
        normals = np.array(
            [
                np.linalg.solve(p[list(ix)], s)
                for ix in combinations(range(6), 3)
                for s in product([-1, 1], repeat=3)
                if abs(np.linalg.det(p[list(ix)])) > 1.0e-8
            ]
        )
        assert abs(abs(p @ unit(normals).T).max(axis=0).min() - span) < 1.0e-8
    for dd in [d, raw]:
        print(
            "deg leaving out one",
            np.round(
                [
                    width(dd, np.delete(XY, j, axis=0), np.delete(DELAY, j))
                    for j in range(6)
                ],
                2,
            ),
        )
    print("lower bounds using published delay ranges")
    for lo, hi in [(2340, 2930), (2180, 3515), (2100, 3940)]:
        print(
            lo,
            hi,
            "0.2,0.4 arcsec",
            round(minwidth(lo, hi, 0.2), 2),
            round(minwidth(lo, hi, 0.4), 2),
            "0.2 without S2",
            round(minwidth(lo, hi, 0.2, [0, 1, 2, 4, 5]), 2),
        )
    for l, h in [(d, d), (raw, raw), (2180, 3515)]:
        print(
            "full masks + 0.2",
            round(l),
            round(h),
            "at any tilt and <=51 deg",
            [round(safe(l, h, 0.2, 0.5, i)[0], 2) for i in [90, 51]],
        )
    print(
        "centre box, extra 0/20/40 days",
        [
            round(safe(2180, 3515, 0.2, 0.5, 90, False, shift=t)[0], 2)
            for t in (0, 20, 40)
        ],
    )
    assert 74.3 < lag_relax(d)[0] < 74.4
    assert (
        abs(width(d) - 15.19) < 0.03
        and abs(width(raw) - 15.42) < 0.03
        and abs(width(4800) - 3.69) < 0.02
    )
    assert 9.4 < minwidth(2180, 3515, 0.2) < 9.5
    assert safe(2180, 3515, 0.2, 0.5, 90)[0] == 0
    assert safe(2180, 3515, 0.2, 0.5, 90, False, [0, 4, 5])[0] == 0
