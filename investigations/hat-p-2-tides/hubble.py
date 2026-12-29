"""Differential test of the published pair in the original extracted WFC3 spectra.
The archived, pulsation-removed white light is used only to cross-check times.
"""

import numpy as np

from waves import HST, T0, P, F, Design, basis, projection, size


def planet_ppm(t):
    # Jacobs et al. eqs 3–4, Table 2. Midpoint of a 33 min group is NOT
    # sufficient here. Only fully occulted groups 19 and 20 survive in eclipse.
    h = ((t - T0 + P / 2) % P - P / 2) * 24
    a = h - (15.9 + 6.7)
    y = 13 + 245 / (1 + (a / np.where(a < 0, 9.1, 3.9)) ** 2)
    return np.where(abs(h - 1.09721 * 24) < 2, 0, y)


def timing_test(curves):
    """Retrospective. Hold transit clock fixed, delay both peaks with periastron."""
    def lag(omega):
        e = 0.509
        nu = np.deg2rad(90 - omega)
        E = 2 * np.arctan(np.sqrt((1 - e) / (1 + e)) * np.tan(nu / 2))
        return -(E - e * np.sin(E)) * P / (2 * np.pi)

    sectors = [Design(c) for c in curves.values()]
    spill = []
    for d in sectors:
        design = d.project(basis(d.t))
        spill.append(np.linalg.lstsq(design, d.project(planet_ppm(d.t)), rcond=None)[0])
    maxima = []
    for rate in np.linspace(-1, 2, 61):
        v = []
        for d in sectors:
            lag_d = lag(191.6 + rate * (d.t - T0) / 365.25) - lag(191.6)
            m = d.project(basis(d.t - lag_d))
            v.append(np.linalg.lstsq(m, d.y, rcond=None)[0])
        w = np.mean(v, axis=0)
        maxima.append([abs(projection(w)), *size(w)])
    return np.max(maxima, axis=0), size(np.mean(spill, axis=0))


def differential(
    h,
    which="blue+red",
    parity=None,
    drift=0,
    slopes=False,
    drop=(),
    f=F,
    omit_eclipse=False,
    tight=False,
    planet=False,
):
    t, flux = [h[k] for k in ("time", which)]
    v = (t - T0) * 24
    q = np.arange(len(t)) // 12
    j = np.arange(len(t)) % 12
    visit = q >= 12
    # Two visits span groups 0–11 and 12–22. Leave out settling, the
    # primary transit and the groups bracketing the secondary contacts.
    exclude = [0, 12, 2, 3, 4, 18, 21, *drop]
    if tight:
        exclude.extend([1, 5, 17, 19, 20, 22])
    ok = ~np.isin(q, exclude)
    ok &= np.arange(len(t)) != 252
    if parity is not None:
        ok &= j % 2 == parity
    if omit_eclipse:
        ok &= abs(v - 1.09721 * 24) > 2.8
    x = []
    for orb in np.unique(q[ok]):
        x.append(q == orb)
        if slopes:
            x.append((q == orb) * (j - 5.5))
    for k in [False, True]:
        for m in np.unique(j[ok]):
            for degree in range(drift + 1):
                x.append((visit == k) * (j == m) * ((q - 11) / 11) ** degree)
    u, s, _ = np.linalg.svd(np.stack(x, axis=1)[ok], full_matrices=False)
    u = u[:, s > 1e-8 * s[0]]
    m = basis(t[ok], f, dt=161.302 / 86400)
    src = 1e6 * np.log(flux[ok] / np.median(flux[ok]))
    if planet:
        src -= 1e6 * np.log1p(planet_ppm(t[ok]) * 1e-6)
    r = src - u @ (u.T @ src)
    a = m - u @ (u.T @ m)
    val = np.linalg.lstsq(a, r, rcond=None)[0]
    pred = m @ HST
    sig = a @ HST

    def rms(y):
        return np.sqrt(np.mean(y * y))

    return (
        val,
        np.array(
            [
                len(r),
                len(r) - u.shape[1] - 4,
                rms(r),
                rms(r - a @ val),
                rms(pred),
                rms(sig),
                sig @ r / (sig @ sig),
                rms(r - sig),
            ]
        ),
        np.unique(q[ok]),
    )


def hst_audit(h):
    v, diagnostic, orbits = differential(h)

    def printrow(tag, v, c):
        print(
            "WFC3",
            tag,
            "amplitudes",
            size(v).round(2),
            "n,dof,null,free,signal,retained,scale,fixed",
            c.round(3),
        )

    printrow("base", v, diagnostic)
    pv, pc, _ = differential(h, planet=True)
    printrow("subtract planet", pv, pc)
    np.testing.assert_allclose([*size(pv), *pc[[3, 6]]], [7.41, 42.03, 40.15, 0.856],
                               rtol=0, atol=0.01)
    for kw in [
        {"parity": 0},
        {"parity": 1},
        {"drift": 1},
        {"slopes": True},
        {"tight": True},
        {"omit_eclipse": True},
        {"which": "blue"},
        {"which": "red"},
        {"drop": range(12, 23)},
        {"drop": range(12)},
        {"drop": range(7, 15)},
    ]:
        a, b, _ = differential(h, **kw)
        printrow(kw, a, b)
    leave = np.array([differential(h, drop=[g])[1][6] for g in orbits])
    print(
        "omit Hubble group range, jackknife scale",
        leave.min(),
        leave.max(),
        leave.std() * np.sqrt(len(leave) - 1),
    )

    # Repeat at nearby pairs with freely fitted phases. Do not interpret this as a
    # random sample of independent modes. The Hubble sequence spans only 1.4 d.
    def gain(c):
        return c[2] ** 2 - c[3] ** 2

    offsets = np.r_[np.arange(-50, -7), np.arange(8, 51)] / 10
    trials = np.array([gain(differential(h, f=F + d)[1]) for d in offsets])
    print(
        "nearby pair gains above published, best shift /d",
        sum(trials >= gain(diagnostic)),
        len(trials),
        offsets[trials.argmax()],
    )
    # Compare the median sampling interval with the center frequency.
    dt = h["time"].reshape(23, 12).mean(1)
    cadence = np.median(np.diff(dt))
    print(
        "Hubble cadence (min), 85th harmonic period (min)",
        cadence * 1440,
        1440 / F.mean(),
    )
    return diagnostic
