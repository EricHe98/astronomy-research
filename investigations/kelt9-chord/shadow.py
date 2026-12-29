"""Offline shadow test. Velocities are barycentric, in km/s."""

import numpy as np
from scipy import ndimage
from scipy.optimize import least_squares, minimize

C_LIGHT = 299792.458
DAYS = ("2025-09-07", "2026-07-03", "2026-07-06")


def path(t, yr, d):
    ph = t * 2 * np.pi / (1.48111916 * 24)
    lam = np.deg2rad(-87.0 - yr * d * 0.31)
    x = 3.1 * np.sin(ph)
    y = (0.20 + 0.0144 * yr * d) * np.cos(ph)
    v = 115 * (x * np.cos(lam) + y * np.sin(lam))
    dist = np.hypot(x, y)
    alpha = np.clip((1.0 - dist) / 0.081, -1, 1)
    area = 0.5 + (np.arcsin(alpha) + alpha * np.sqrt(1.0 - alpha**2)) / np.pi
    return v, area


def rotation(v, radius=115.0, eps=0.35):
    b = np.maximum(0, 1 - (v / radius) ** 2)
    p = 2 * (1 - eps) * np.sqrt(b) + 0.5 * np.pi * eps * b
    return p / p.sum()


def tracks(t, yr):
    return [path(t, yr, d) for d in [1, 0, -1]]


def summary(ccf, t, V, yr, zero=-18.0, sub=25, width=6.6, detrend=False):
    # area-projected gain for shadows at trial translations relative to each prediction
    shifts = np.arange(-195, 196)
    records = []
    for v, a in tracks(t, yr):
        B = np.stack([np.ones(len(t)), t], axis=1) if detrend else np.ones((len(t), 1))
        k = a - B @ np.linalg.lstsq(B, a, rcond=None)[0]
        residual = ccf - B @ np.linalg.lstsq(B, ccf, rcond=None)[0]
        if sub:
            residual = residual - ndimage.gaussian_filter1d(residual, sub / 2, axis=1)
        w = ndimage.gaussian_filter1d(residual, width / 2, axis=1)
        series = np.array(
            [np.interp(shifts + v0 + zero, V, row) for v0, row in zip(v, w)]
        )
        # subtracting the temporal mean (or trend) at fixed pixel before following a moving track
        records.append(a @ series / (k @ k) * 1.0e6)
    return np.array(records)


# Four carbon lines. NIST ASD Ritz vacuum wavelengths (nm), 3s 3P* to 3p 3D.
REST = np.array([1068.60110, 1068.82754, 1069.41774, 1071.02668])
OMEGA = 2 * np.pi / (24 * 1.48111916)


def load():
    with np.load("shadow.npz") as a:
        return [
            {k[len(day) + 1 :]: a[k] for k in a.files if k.startswith(day + "_")}
            for day in DAYS
        ]


def stellar(d):
    """Broad absorption outside transit, independently of the moving residual."""
    x = d["w"]
    y = d["f"][np.abs(d["t"]) > 2.05].astype(float).mean(0)
    q = (x - x.mean()) / 2.0
    z = C_LIGHT * np.log(x[:, None] / np.r_[REST, 1069.26066, 1069.72138])
    a = np.arange(-170, 170.01, 0.125)

    def residual(p):
        u, r, s = p
        model = ndimage.gaussian_filter1d(rotation(a, r, 0.35), s * 8)
        M = np.column_stack([np.ones(len(q)), q, q * q, np.interp(z - u, a, model)])
        co = np.linalg.lstsq(M, y, rcond=None)[0]
        return M @ co - y

    fit = least_squares(residual, [-18, 115.0, 6], bounds=([-40, 80, 2], [0, 155, 22]))
    assert fit.success
    return fit.x


def carbon(
    d,
    omit=None,
    drift=False,
    tilt=False,
    width=6.6,
    use=None,
    integrate=False,
    details=False,
    pulsation=False,
):
    """Retrospective fit at the original order sampling. Four disjoint intervals.
    Remove each wavelength's mean and a local background on each sequence.
    Apply the same projections to the moving template. Use one positive amplitude.
    """
    yr = float(d["yr"])
    t = d["t"]
    u = C_LIGHT * (d["w"][None, :] / REST[:, None] - 1)
    k, l = np.where((u >= -80) & (u <= -22))
    assert len(set(l)) == len(k)
    x = u[k, l]
    if use is None:
        use = np.ones(len(t), bool)
    y = d["f"][use][:, l].astype(float) * 1.0e3
    t = t[use]
    B = np.array([t**j for j in range(int(drift) + 1)])
    if pulsation:
        z = t * (2 * np.pi / 7.587)
        B = np.vstack([B, np.sin(z), np.cos(z)])
    M = np.array([(k == i) * x**j for i in range(4) for j in range(int(tilt) + 1)])
    L = np.eye(len(t)) - np.linalg.pinv(B) @ B
    R = np.eye(len(k)) - np.linalg.pinv(M) @ M
    keep = np.ones(len(k)) if omit is None else (k != omit)
    rr = (L @ y @ R) * keep
    sub = t[:, None] + (np.arange(-4, 5) * (0.15 / 9) if integrate else np.zeros(1))
    phi = sub * OMEGA
    area = {i: path(sub, yr, i)[1] for i in [1, 0, -1]}

    def score(p, sign=1, detail=False):
        offset, s = p
        vel = -18.0 - offset * np.cos(phi) + s * np.sin(phi) / OMEGA
        model = (
            area[sign][:, :, None] * np.exp(-0.5 * ((x - vel[:, :, None]) / width) ** 2)
        ).mean(axis=1)
        Z = L @ model @ R * keep
        xy = (Z * rr).sum()
        scale = max(xy, 0) / (Z * Z).sum()
        # Common 6 ppt reference scale. Never use these nominal gains as probabilities.
        gain = xy * scale / 36
        if detail:
            return np.array([gain, scale])
        return -gain

    def pred(sign):
        angle = np.deg2rad(-87.0 - sign * yr * 0.31)
        return [
            -115 * (0.2 + sign * yr * 0.0144) * np.sin(angle),
            115 * 3.1 * OMEGA * np.cos(angle),
        ]

    fits = [
        minimize(score, guess, method="Nelder-Mead", bounds=((16, 47), (-7, 9)))
        for guess in (pred(1), pred(0))
    ]
    p = min(fits, key=lambda q: q.fun)
    assert p.success
    out = np.r_[p.x, score(p.x, detail=True), [-score(pred(i), i) for i in (1, 0, -1)]]
    if details:
        # Rival with the old b but favorable extreme rotation (119), zero point (-21)
        # and free slope. Include the zero-velocity slope alternative too.
        s = np.linspace(-7, 9, 161)
        old = max(-score([0.202 * 119 + 3, i], 0) for i in s)
        still = max(-score([u0, 0]) for u0 in np.arange(16, 47, 0.1))
        return np.r_[out, old, still]
    return out


def diagnostics(d):
    t = d["t"]
    blocks = np.arange(len(t)) // 4
    omits = np.stack([carbon(d, use=blocks != j) for j in np.unique(blocks)])
    # Delete contiguous blocks and display the larger systematics separately.
    jk = np.std(omits[:, :2], axis=0) * np.sqrt(len(omits) - 1)
    choices = [{"omit": i} for i in range(4)]
    choices.extend(
        [
            {"tilt": True},
            {"drift": True},
            {"width": 9.0},
            {"integrate": True},
            {"use": abs(t + 0.65) > 0.65},
        ]
    )
    variants = np.array([carbon(d, **kw) for kw in choices])
    return jk, variants, omits


def scorecards(ds):
    # Last two nights have equal weight. Apply a common velocity translation
    # across them, preserving correlated structure between neighboring lines.
    shifts = np.arange(-195, 196)
    idx = (np.abs(shifts) >= 45) & (np.abs(shifts) <= 165)

    def measure(key, **kw):
        return np.array(
            [summary(d[key], d["t"], d["V"], float(d["yr"]), **kw) for d in ds]
        )

    raw = measure("profiles")
    no7 = measure("skip7")
    slope = measure("profiles", detrend=True)
    july = raw[1:].mean(axis=0)
    bg = july[:, idx].T
    inj = np.mean([d["injection"] for d in ds[1:]], axis=0)
    n = []
    for i, a in enumerate(inj):
        z = bg + a
        n.append(int(((z.argmax(axis=1) == i) & (z[:, i] > 0)).sum()))
    return raw, no7, slope, np.array(n), bg


def verify(audit=False):
    ds = load()
    raw, no7, slope, n, bg = scorecards(ds)
    m = raw[:, :, 195]
    print("SPIRou projections, ppm (outward / unchanged / reversed)", m.round(1))
    np.testing.assert_allclose(
        m, [[816, -181, -520], [470, -190, -181], [689, 154, -565]], atol=0.55, rtol=0
    )
    assert np.all(m[1:, 0] > 0) and np.all(m[1:, 0, None] > m[1:, 1:])
    for kind in (raw, no7):
        j = kind[1:].mean(axis=0)
        print("July mean, zero at -21 / -18 / -15 km/s", j[:, 192:199:3].T.round(1))
        assert np.all(j[0, 192:199] > 0) and np.all(j[0, 192:199] > j[1:, 192:199])
    print("July, temporal slope", slope[1:, :, 195].mean(0).round(1))
    print(
        "Translated trials:",
        n,
        "of",
        len(bg),
        "background RMS scale",
        bg.std(0).round(1),
    )
    np.testing.assert_array_equal(n, [189, 208, 237])
    assert len(bg) == 242 and min(n[:2] / len(bg)) >= 0.70
    for i, d in enumerate(ds):
        t = d["t"]
        assert len(np.unique(d["ids"])) == len(t) == [33, 32, 33][i]
        assert len(d["L"]) == [67, 59, 56][i]
        assert np.all(np.diff(t) > 0) and np.all(np.isfinite(d["f"]))
        np.testing.assert_allclose(
            t,
            24 * ((d["btjd"] - 1162.09128 + 0.74055958) % 1.48111916 - 0.74055958),
            atol=1e-9,
            rtol=0,
        )
        ref = stellar(d)
        q = carbon(d, details=True)
        print(
            DAYS[i],
            "stellar velocity and projected rotation",
            ref[:2].round(2),
            "shadow offset, slope, gains and scale",
            q.round(2),
        )
        np.testing.assert_allclose(
            ref[:2],
            [[-19.96, 116.61], [-16.84, 116.71], [-18.45, 117.12]][i],
            atol=0.15,
            rtol=0,
        )
        np.testing.assert_allclose(
            q[:2], [[32.51, 0.44], [32.68, 4.86], [31.97, 3.17]][i], atol=0.02, rtol=0
        )
        if audit:
            jk, variants, blocks = diagnostics(d)
            wobble = carbon(d, pulsation=True, details=True)
            drift = int(np.round(d["berv"].mean() - ds[0]["berv"].mean()))
            print(
                "4-sequence jackknife",
                jk.round(2),
                "block span",
                np.ptp(blocks[:, 0]).round(2),
                "terrestrial control",
                round(raw[i, 0, 195 + drift], 1),
            )
            print(
                "Omit one line, local tilt, time slope, wider line, smear, mask planet",
                variants[:, :2].round(2),
            )
            print("Free pixel pulsations", wobble.round(2))
            assert np.max(np.abs(variants[:, 0] - q[0])) < 1.6
            assert np.max(np.abs(blocks[:, 0] - q[0])) < 1.9
            assert 30.0 < wobble[0] < 35.0 if i else wobble[0] < 16.01
    print(
        "PASS | 98 SPIRou sequences, two reserved nights. Velocity drift during a crossing is unstable."
    )
