"""Independent instruments, continuum choices, and column-density sensitivity."""

import numpy as np

import measure as m


def status(d):
    # ESO 68.C-0548(A): OB names explicitly OFF, plus 24 Sep OFF in
    # Brandeker et al. (2004), Table 1 despite an ON label in the product.
    off = (d["instrument_name"] == "UVES") & (
        (
            (np.isin(d["night"], [52279, 52289, 52313, 52314, 52315, 52540]))
            & (d["t_exptime"] > 1200)
        )
        | (d["night"] == 52306)
    )
    uncertain = (d["instrument_name"] == "UVES") & (d["night"] == 52538)
    return np.select([off, uncertain], ["offset", "sep22"], default="direct")


def response(d):
    # Resolution-dependent matched area for the lower-resolution instruments.
    y = d["flux"].astype(float)
    a = np.empty(y.shape[:2])
    for r in np.unique(d["res"]):
        i = d["res"] == r
        a[i] = m.matched(y[i], np.hypot(m.C / (2.355 * r), 0.75))
    return a


def independent(d, verbose=True):
    out = {}
    for inst in ("UVES", "FEROS"):
        sub = m.pick(d, d["instrument_name"] == inst)
        tag = status(sub)
        y = sub["flux"].astype(float)
        z = np.c_[
            m.measure(y)[:, :2],
            m.measure(y, width=7, side=(10, 24))[:, 0],
            response(sub)[:, :2],
        ]
        if verbose:
            print(inst, "flags", np.unique(tag, return_counts=True))
            for k in ("offset", "sep22"):
                if np.any(tag == k):
                    print(k, "individual 3859 areas", z[tag == k, 0].round(2))
        ok = tag == "direct"
        sd = m.pick(sub, ok)
        n, s, a, yr, g = m.collect(sd, z[ok])
        out[inst] = (n, s, a, yr, g)
        for j, t in enumerate(yr):
            mask = s == t
            e = m.se(a[mask]) if mask.sum() > 1 else np.full(g.shape[1], np.nan)
            if verbose:
                print(
                    inst,
                    t,
                    mask.sum(),
                    g[j].round(3),
                    e.round(3),
                    "night median",
                    np.median(a[mask], axis=0).round(3),
                )
        if inst == "UVES" and verbose:
            for use in (tag != "offset", np.ones(len(y), bool)):
                p = m.collect(m.pick(sub, use), z[use])[-1]
                print(
                    "Early comparison including", len(p), "seasons", p[:2, 0].round(3)
                )
    return out


def columns(d):
    """Invert two ground lines jointly, screen model. Include a spread in b."""
    from scipy.optimize import least_squares
    from scipy.special import ndtr

    y = d["flux"].astype(float)
    z = m.measure(y)[:, :2]
    obs, se = m.blocks(d, z)
    # The offset windows estimate scatter including imperfect stellar normalization.
    controls = np.array([m.eras(d, m.measure(y[:, :2], at=t)) for t in m.OFFSETS])
    se = np.maximum(se, np.std(controls, axis=0, ddof=1))
    u = np.arange(-8, 8.001, 0.025)

    def area(n, b, R):
        tau = 1.497e-3 * n * m.F[:2] * m.LINES[:2] / b
        sigma = np.hypot(m.C / (2.355 * R), 0.30)
        kernel = ndtr((5 - u) / sigma) - ndtr((-5 - u) / sigma)
        return (
            np.trapezoid(-np.expm1(-tau[:, None] * np.exp(-((u / b) ** 2))) * kernel, u)
            * m.LINES[:2]
            * (1e3 / m.C)
        )

    def fit(o, e, b=0.80, R=115000):
        s = least_squares(
            lambda n: (area(n[0], b, R) - o) / e, [2.0], bounds=(0.001, 15)
        )
        return s.x[0], float(1 / np.linalg.norm(s.jac)), 2 * s.cost

    result = []
    for v, e in zip(obs, se):
        central = fit(v, e)
        limits = np.array(
            [fit(v, e, b, r)[0] for b in (0.4, 0.95) for r in (95000, 125000)]
        )
        result.append([*central, limits.min(), limits.max()])
    print("COG error floors", se.round(3))
    print("COG N, local err, cost, b+resolution envelope", np.round(result, 3))
    return np.array(result)


def rival(d):
    y = d["flux"].astype(float)
    cases = {}
    for name, z in [
        ("fixed", m.measure(y)),
        ("4", m.measure(y, width=4)),
        ("7", m.measure(y, width=7)),
        ("quartic", m.measure(y, side=(8, 34), order=4)),
        ("narrow", m.measure(y, side=(6, 15))),
        ("wide", m.measure(y, side=(8, 24))),
        ("matched", m.matched(y)),
    ]:
        g = m.eras(d, z)
        a, b, _, c = g[:, 0]
        cases[name] = [a, b, c, c - b, (c - b) / (a - b)]
    print("HARPS primary early, low, end, end–low, R")
    for k, v in cases.items():
        print(k, np.round(v, 3))
    return cases
