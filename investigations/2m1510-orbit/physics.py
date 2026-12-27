"""Period sensitivity, physical scale and season errors. Post-forecast checks."""

import numpy as np
from forecast import errors
from orbit import INC, PE, T0, fit, mean_sec, rv
from scipy.optimize._numdiff import approx_derivative


def nights(d, field="split"):
    n = d.groupby("night")[["bjd", field]].mean().rename(columns={field: "split"})
    # working uncertainties always follow the original measurement
    s = d.assign(err=errors(d)).groupby("night").err.max().to_numpy()
    return n.bjd.to_numpy(), n.split.to_numpy(), s


def physical(u):
    p, tp, e, w, k, _ = u
    a = p * 86400 * k * np.sqrt(1 - e**2) / (2 * np.pi * np.sin(INC))
    mass = (2 * np.pi / (p * 86400)) ** 2 * a**3 / 1.2668653e8
    offset = tp + p * mean_sec(e, np.deg2rad(w)) / (2 * np.pi) - T0
    return np.array(
        [p, e, w, k, a / 149597870.7, mass, 24 * offset, 24 * (offset + (p - PE) * 100)]
    )


def uncertainty(d):
    t, y, s = nights(d)
    u, g, j = fit(t, y, s)

    def derive(x):
        return physical(np.r_[x, 0])

    h = approx_derivative(derive, u[:5], abs_step=1.0e-6)
    standard = np.sqrt(np.diag(h @ np.linalg.inv(j.T @ j) @ h.T))

    def out(t, y, s):
        v, _, _ = fit(t, y, s)
        return physical(v)

    alt = np.array(
        [out(*nights(d, f)) for f in ["blue", "red", "prox", "broad", "narrow"]]
        + [out(t[s == 1], y[s == 1], s[s == 1]), out(t, y, np.ones_like(y))]
    )
    season = np.searchsorted([58000, 58500, 60000], t)
    cuts = np.array([out(t[q], y[q], s[q]) for k in range(4) if np.any(q := season != k)])
    jack = np.sqrt(0.75 * np.sum((cuts - cuts.mean(axis=0)) ** 2, axis=0))
    shift = np.max(abs(alt - physical(u)), axis=0)
    return u, g, standard, jack, shift, np.hypot(np.maximum(standard, jack), shift), alt, cuts


def aliases(t, y, s):
    # Dense unsigned grid across the measured-period neighborhood. For each trial
    # orbit solve the linear K sum, then refine the best point at each local minimum.
    ps = np.arange(20.50, 21.301, 0.002)
    w, phase, e = np.meshgrid(
        np.arange(180, 360, 15), np.arange(-24, 24) / 48, [0.1, 0.25, 0.4, 0.55]
    )
    w, phase, e = [a.reshape(-1, 1) for a in (w, phase, e)]
    best = []
    for p in ps:
        tp = T0 + p * phase
        model = abs(rv(t, [p, tp, e, w, 1.0, 0.0]))
        k = np.sum(model * (y / s**2), axis=1) / np.sum((model / s) ** 2, axis=1)
        cost = np.sum(((k[:, None] * model - y) / s) ** 2, axis=1)
        i = cost.argmin()
        best.append([cost[i], p, tp[i, 0], e[i, 0], w[i, 0], k[i], 0.0])
    peaks = []
    for i in range(1, len(ps) - 1):
        if best[i][0] <= min(best[i - 1][0], best[i + 1][0]):
            z = np.array(best[i][1:])
            z[1] = np.clip(z[1], T0 - 9.999, T0 + 9.999)
            z[4] = np.clip(z[4], 15, 65)
            u, g, _ = fit(t, y, s, guess=z)
            if not any(abs(u[0] - j[1]) < 1.0e-5 for j in peaks):
                peaks.append((float(g @ g), float(u[0])))
    return sorted(peaks)


def precession(d):
    for field in ("split", "blue", "red", "prox", "narrow", "broad"):
        t, y, s = nights(d, field)
        u, g, j = fit(t, y, s, p=PE, anchor=True, rate=None)
        print(field, round(u[5]), round(np.linalg.inv(j.T @ j)[-1, -1] ** 0.5), round(g @ g, 3))
        if field == "split":
            for k in (0, -343):
                v, h, _ = fit(t, y, s, p=PE, anchor=True, rate=k)
                print(k, round(h @ h - g @ g, 4), v[0], max(abs(rv(t, v) - rv(t, u))))
            z = fit(t, y, s, rate=None)
            print("free drift", z[0], np.linalg.inv(z[2].T @ z[2])[-1, -1] ** 0.5)


def stats(d):
    u, g, st, jk, sh, err, alt, cuts = uncertainty(d)
    print(
        "orbit,formal,season,method,combined",
        np.round(np.array([physical(u), st, jk, sh, err]).T, 6),
    )
    print("alt", alt[:, [0, 5]].round(5), "deletions", cuts[:, [0, 5]].round(5))
    t, y, s = nights(d)
    print("sign reversals", np.sum(np.sign(d.red_blue - 1) != np.sign(rv(d.bjd, u))))
    print(
        "max exposure",
        max(abs(rv(d.bjd + d.seconds / 172800, u) - rv(d.bjd - d.seconds / 172800, u))),
    )
    print(
        "rms",
        np.mean((abs(rv(t, u)) - y) ** 2) ** 0.5,
        "resolved",
        np.mean((abs(rv(t, u)) - y)[s == 1] ** 2) ** 0.5,
    )
    precession(d)
    peaks = aliases(t, y, s)
    assert abs(peaks[0][1] - u[0]) < 1.0e-5 and peaks[1][0] > 600
    print("peaks", peaks[:5])
    t0 = d.bjd.to_numpy()
    dense = t0[:, None] + d.seconds.to_numpy()[:, None] / 86400 * np.linspace(-0.5, 0.5, 31)
    print("midpoint bias", np.max(abs(rv(dense, u).mean(axis=1) - rv(t0, u))))
    signed = y * np.sign(d.groupby("night").red_blue.mean().to_numpy() - 1)
    assert np.all(np.sign(signed) == np.sign(rv(t, u)))
    print("signed fit", fit(t, signed, s, sign=True)[0])
    # Contrast ordering is inferred from the same spectra. Check for harmonics
    # without putting the eclipsing period in an initial guess.
    from scipy.signal import lombscargle

    freq = np.linspace(0.01, 0.5, 45001)
    power = lombscargle(
        t - t[0], signed, 2 * np.pi * freq, floating_mean=True, normalize=True, weights=1 / s**2
    )
    print("signed sinusoid peak", 1 / freq[power.argmax()], power.max())
    print("central line vs RV", np.max(abs(rv(t, u) - rv(t, fit(t, signed, s, sign=True)[0]))))
