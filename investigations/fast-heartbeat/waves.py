import numpy as np
from spatial import C, PER, T0, GROUPS, data, prep, phase, response
from ground import design, scan, F25

EDGES = {8, 11, 62, 64, 89}
SEASONS = [[s for s in S if s not in EDGES] for S in GROUPS]


def light(s):
    t, raw, xy, dt, _ = data(s)
    times = t
    t, y, k = prep(t, raw, xy)
    sky = np.nanmedian(raw[np.isin(times, t)], axis=1)
    sky = sky / np.median(sky)
    xy = xy[k]
    rho = np.linalg.norm(xy, axis=1)
    x = np.column_stack((response(xy, np.zeros((1, 2))).T, (rho < 2).astype(float)))
    # 1-hour bins, never across observing gaps. Preserve target, unsmoothed sums.
    a = y @ x
    b = np.floor((t - t.min()) * 24).astype(int)
    n = np.bincount(b)
    ix = n > 0

    def mean(v):
        return np.bincount(b, v)[ix] / n[ix]

    return np.column_stack(
        (
            mean(t),
            mean(a[:, 0]),
            mean(a[:, 1]),
            np.full(sum(ix), s),
            n[ix] * dt,
            mean(sky),
        )
    )


def curve(s):
    f = C / f"hour-{s}.npy"
    if not f.exists():
        np.save(f, light(s))
    return np.load(f)


def profile(data, mask=(-0.05, 0.20), order=5, channel=1, clock=F25, detrend=True):
    ph = phase(data[:, 0])
    a = data[(ph < mask[0]) | (ph > mask[1])]
    t = a[:, 0]
    y = a[:, channel]
    sec = a[:, 3].astype(int)
    U = (sec[:, None] == np.unique(sec)).astype(float)
    if detrend:
        m = (t @ U) / U.sum(0)
        U = np.c_[U, U * (t[:, None] - m)]
    # Eclipse amplitudes can beat at nearby frequencies in the coarse aperture.
    U = np.c_[
        U,
        design(
            t,
            np.r_[np.arange(1, order + 1) / PER, 0.549783, 1.099566, 0.63311, 1.26622],
        ),
    ]
    w = np.sqrt(a[:, 4])
    X = w[:, None] * np.c_[U, design(t, clock)]
    y = y * w
    b = np.linalg.lstsq(X, y, rcond=1e-9)[0]
    return dict(cycle=sec, X=X, y=y, t=t, w=w, b=b[-2:], amp=np.linalg.norm(b[-2:]))


def byyear(d):
    return [d[np.isin(d[:, 3], S)] for S in SEASONS]


def strength(x):
    # Sector-by-sector fits cost two phase columns each. All three neighboring
    # clocks enter the trend model only in the seasonal stress fit.
    rows = []
    for s in np.unique(x[:, 3]):
        d = x[x[:, 3] == s]
        a = profile(d, order=2)
        y = a["X"][:, -2:]
        U = a["X"][:, :-2]
        y = y - U @ (np.linalg.pinv(U) @ y)
        info = np.linalg.eigvalsh(y.T @ y)
        rows.append([s, len(a["t"]), a["amp"], *a["b"], info.min(), info.max()])
    return np.array(rows)


def baseline(a):
    t = a[:, 0]
    e = np.rint((t - T0) / PER)
    ph = np.abs(phase(t))
    out = []
    for k in np.unique(e):
        ref = (e == k) & (ph > 0.041) & (ph < 0.085)
        trough = (e == k) & (ph < 0.021)
        # Keep one sector at a time to eliminate camera baseline offsets.
        for s in np.unique(a[trough, 3]):
            r = ref & (a[:, 3] == s)
            m = trough & (a[:, 3] == s)
            if r.sum() >= 8 and m.sum() >= 6:
                out.append([s, k, a[r, 1].mean() - a[m, 1].mean()])
    return np.array(out)


def leaveout(a):
    sec = np.unique(a[:, 3])
    v = np.array([profile(a[a[:, 3] != s])["b"] for s in sec])
    # The largest quadrature scale avoids tiny radial error near the origin.
    cov = np.cov(v.T) * (len(sec) - 1) ** 2 / len(sec)
    return v, np.sqrt(np.linalg.eigvalsh(cov).max())


def empirical(a):
    freq = np.arange(0.56, 1.03, 0.0031)
    keep = np.ones(len(freq), bool)
    for val in [0.549783, 0.63311, 0.70058, 0.73104, 0.762049, 0.77910]:
        keep &= np.abs(freq - val) > 0.013
    # Remove harmonics where the orbital waveform itself leaks.
    keep &= np.abs(freq * PER - np.rint(freq * PER)) > 0.15
    return freq[keep], scan(a, freq[keep])[0]


def recovery(a, n=512):
    # Modulate an injected wave by sector. Even if phases jump every sector
    # the per-sector power statistic should continue to recover the signal.
    # Add it to the late data without subtracting the actual signal or red noise.
    rng = np.random.default_rng(139)
    injections = [0.5, 1.0, 1.5, 3.0]
    rows = strength(a)
    grid = np.linspace(F25 - 0.006, F25 + 0.006, 241)
    freq = rng.uniform(grid.min(), grid.max(), n)
    injected = []
    for s, _, _, b1, b2, *_ in rows:
        z = profile(a[a[:, 3] == s], order=2)
        angles = rng.uniform(0.0, 2 * np.pi, n)
        amp = 1 + 0.1 * rng.normal(size=n)
        sig = np.cos(2 * np.pi * (z["t"][:, None] - T0) * freq + angles) * amp
        mat = np.linalg.pinv(z["X"])[-2:] @ (sig * z["w"][:, None])
        projected = (
            np.array([b1, b2])[:, None] + np.asarray(injections)[:, None, None] * mat
        )
        injected.append(np.linalg.norm(projected, axis=1))
    return np.median(rows[:, 2]), np.median(injected, axis=0)


def nearby(z):
    """Separate the 24th and 25th terms, with their immediate rivals fitted too."""

    def solve(i):
        X = np.c_[
            z["X"][i, :-2],
            z["w"][i, None] * design(z["t"][i], [0.70058, 0.73104, F25, 1.24940]),
        ]
        b = np.linalg.lstsq(X, z["y"][i], rcond=1e-8)[0][-8:].reshape(2, 4)
        return b[:, 1:3].T

    v = solve(slice(None))
    unit = z["cycle"]
    reps = np.array([solve(unit != j) for j in np.unique(unit)])
    n = len(reps)
    sd = [
        np.sqrt(np.linalg.eigvalsh(np.cov(r.T) * (n - 1) ** 2 / n).max())
        for r in reps.transpose(1, 0, 2)
    ]
    return np.column_stack([np.linalg.norm(v, axis=1), sd])
