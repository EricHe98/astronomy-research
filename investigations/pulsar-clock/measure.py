"""Day/campaign inference for the retrospective TESS finding and its ground test."""

import numpy as np
from sectors import HS, H, baseline, center, matrix, series
from timing import regress

GOOD = (67, 94, 104)


def window(z, s):
    return tuple(z[f"t{s}"][[0, -1]])


def asn(z, tag, mid, half=60, band="g", veto=-1):
    a = z[tag]
    return a[
        (a["band"] == band) & (abs(a["t"] - mid) < half) & (a["e"] > 0) & ((a["q"] & veto) == 0)
    ]


def design(t, y, dt, ground=None, c=H, hs=HS):
    x = np.column_stack([baseline(t), matrix(t, c, dt, hs)])
    if ground is None:
        return center(t, x), center(t, y)
    u = np.unique(ground["cam"], return_inverse=True)[1]
    x = np.column_stack([np.eye(u.max() + 1)[u], x])
    return x / ground["e"][:, None], y / ground["e"]


def coef(t, x, y, days=1, n=8):
    g = np.floor(t / days)
    b = regress(x, y)[0][-n:]
    # Deleting a block may remove an entire camera. lstsq drops the empty column.
    pieces = []
    for k in np.unique(g):
        mask = g != k
        a = x[mask]
        if np.linalg.matrix_rank(a[:, np.any(a != 0, axis=0)]) != np.any(a != 0, axis=0).sum():
            raise ValueError("rank deficient deletion")
        pieces.append(regress(a, y[mask])[0][-n:])
    return b, np.array(pieces)


def gfit(a, days=1, dt=90, c=H):
    t = a["t"]
    return coef(t, *design(t, a["f"], dt, a, c), days=days)


def tf(t, y, d, days=1, c=H):
    return coef(t, *design(t, y, d, c=c), days=days)


def waves(b):
    return b[..., ::2] + 1j * b[..., 1::2]


def turn(z):
    return np.angle(z) / (2 * np.pi)


def ratio(b):
    z = waves(b)
    return z[..., 1] / z[..., 0]


def features(b):
    z = waves(b)
    # Amplitudes, phases, beat/spin, phase difference, and sideband asymmetry.
    return np.concatenate(
        [
            abs(z),
            turn(z),
            np.stack([abs(ratio(b)), turn(ratio(b)), abs(z[..., 1]) - abs(z[..., 3])], axis=-1),
        ],
        axis=-1,
    )


def jk(a):
    return np.std(a, axis=0) * np.sqrt(len(a) - 1)


def error(b, delete):
    d = features(delete) - features(b)
    d[..., 4:8] -= np.round(d[..., 4:8])
    d[..., 9] -= np.round(d[..., 9])
    return jk(d)


def ground_test(tess, gd, tag="curve", days=1, veto=-1, half=60):
    data = [asn(gd, tag, np.mean(window(tess, s)), half, veto=veto) for s in GOOD]
    fits = [gfit(d, days) for d in data]
    # Pool via a joint fit with a separate baseline and cadence selection in each season.
    from scipy.linalg import block_diag

    x0 = []
    x1 = []
    ys = []
    ts = []
    for a in data[::2]:
        x, y = design(a["t"], a["f"], 90, a)
        x0.append(x[:, :-8])
        x1.append(x[:, -8:])
        ys.append(y)
        ts.append(a["t"])
    x = np.column_stack([block_diag(*x0), np.vstack(x1)])
    pool = coef(np.hstack(ts), x, np.hstack(ys), days=days)
    refs = [tf(*series(tess, s))[0] for s in GOOD]
    axis = ratio(refs[1]) - (ratio(refs[0]) + ratio(refs[2])) / 2
    axis /= abs(axis)
    unit = waves(refs[1])[1] / abs(waves(refs[1])[1])

    def contrast(a, b):
        return np.stack(
            [
                ((ratio(a) - ratio(b)) * np.conj(axis)).real,
                ((waves(a)[..., 1] - waves(b)[..., 1]) * np.conj(unit)).real,
                abs(waves(a)[..., 1]) - abs(waves(b)[..., 1]),
            ],
            axis=-1,
        )

    tests = []
    mid, dmid = fits[1]
    for other, dother in [pool, fits[0], fits[2]]:
        value = contrast(mid, other)
        sigma = np.hypot(jk(contrast(dmid, other)), jk(contrast(mid, dother)))
        tests.append((value, sigma))
    return fits, pool, tests


def randomize(t, x, y, days=1, iterations=32768, seed=22716):
    """Wild sign calibration with common signs for all tested waves in a day."""
    rng = np.random.default_rng(seed)
    idx = np.unique(np.floor(t / days), return_inverse=True)[1]
    # Restricted fit under the null for each pair. Residualize against all other waves.
    parts = []
    for j in range(4):
        cols = np.arange(x.shape[1] - 8 + 2 * j, x.shape[1] - 6 + 2 * j)
        v = np.delete(x, cols, axis=1)
        a = x[:, cols] - v @ regress(v, x[:, cols])[0]
        q = np.linalg.qr(a, mode="reduced")[0]
        r = y - v @ regress(v, y)[0]
        z = np.zeros((idx.max() + 1, 2))
        np.add.at(z, idx, q * r[:, None])
        parts.append(z)
    # Whiten each score using the second moment of its null sign distribution.
    a = np.hstack([z @ np.linalg.inv(np.linalg.cholesky(z.T @ z).T) for z in parts])

    def stat(z):
        return np.sum(z.reshape(-1, 4, 2) ** 2, axis=2)

    obs = stat(a.sum(0))[0]
    cnt = np.zeros(4, int)
    multi = np.zeros(4, int)
    for start in range(0, iterations, 1024):
        signs = 2 * rng.integers(0, 2, (min(1024, iterations - start), len(a))) - 1
        h = stat(signs @ a)
        cnt += (h >= obs - 1.0e-10).sum(0)
        multi += (h.max(1)[:, None] >= obs - 1.0e-10).sum(0)
    return obs, cnt, multi


def imfit(z, s):
    a = z[f"gram{s}"]
    b = z[f"map{s}"]
    x0, y0, dt = z[f"pos{s}"]
    full = np.linalg.solve(a.sum(0), b.sum(0))[-8:]
    leaves = np.linalg.solve(a.sum(0) - a, b.sum(0) - b)[:, -8:]
    vals = np.concatenate([full[None, :, :], leaves], axis=0)
    # Project sky-subtracted maps along the full aperture phase before estimating centres.
    t, y, _ = z[f"ap{s}"]
    v = waves(tf(t, y, dt)[0])[:2]
    projected = ((vals[:, :4:2] + 1j * vals[:, 1:4:2]) * np.conj(v / abs(v))[None, :, None]).real
    yy, xx = np.indices((11, 11))
    k = (np.hypot(xx - x0, yy - y0) < 1.95).ravel()
    xy = np.column_stack([xx.ravel(), yy.ravel()])
    cent = projected[:, :, k] @ xy[k] / projected[:, :, k].sum(2, keepdims=True)
    return projected[0].reshape(2, 11, 11), cent[0], jk(cent[1:]), jk(cent[1:, 1] - cent[1:, 0])


def grid(t, y, d, frequencies, term=1, ground=None):
    """Profile one frequency, refitting all companion waves at each trial."""
    from timing import trig

    x, v = design(t, y, d, ground)
    # A new term (e.g. twice the beat) keeps the original four waves in place.
    base = x if term is None else np.delete(
        x, [x.shape[1] - 8 + term*2, x.shape[1] - 7 + term*2], axis=1)
    q = np.linalg.qr(base, mode="reduced")[0]
    r = v - q @ (q.T @ v)
    out = []
    for f in frequencies:
        a = trig((t - t[0]) * f)
        a = center(t, a) if ground is None else a / ground["e"][:, None]
        a -= q @ (q.T @ a)
        p = a.T @ r
        out.append(p @ np.linalg.solve(a.T @ a, p) / (r @ r) * len(t))
    return np.array(out)


def aliases(t, y, d, term=1, ground=None):
    from timing import ORB

    freq = 1 / np.sqrt(H[1] ** 2 + 4 * H[2] * (np.mean(t) - H[0])) - HS[term] / ORB
    guesses = [freq, 432.0 - freq]
    result = []
    for f in guesses:
        a = f + np.arange(-100, 101) * 0.001
        gain = grid(t, y, d, a, term, ground)
        i = np.argmax(gain)
        result.append((f, gain[100], a[i], gain[i]))
    return np.array(result)


def transfer(t, y, d, seed=1091):
    """Inject the *same* weak beat into residuals at each actual observing window.

    Use day signs for within-day correlation. Include non-sinusoidal pulses and
    additional orbital sidebands omitted from the refit, with independent phases.
    """
    from timing import DAY, ORB, orbit, phase, trig

    x, v = design(t, y, d)
    pin = np.linalg.pinv(x)
    b = pin @ v
    r = v - x @ b
    levels = np.unique(np.floor(t), return_inverse=True)[1]
    daily = np.array([pin[-8:] @ (r * (levels == k)) for k in np.unique(levels)])
    spin = abs(waves(b[-8:])[0])
    rng = np.random.default_rng(seed)
    n = 4096
    # Range and pulse components are stress tests, not estimated astrophysical priors.
    trial = rng.choice([-1.0, 1.0], (n, len(daily))) @ daily
    for h, order, rel in [
        (0, 1, 1),
        (1, 1, 0.2),
        (2, 1, 0.45),
        (-1, 1, 0.3),
        (0, 2, 0.8),
        (2, 2, 0.8),
        (3, 1, 0.4),
        (0, 3, 0.5),
    ]:
        xx = trig(order * phase(t, H) - h * orbit(t)) * np.sinc(d * (order / H[1] - h / ORB) / DAY)
        trial += spin * rel * trig(rng.random(n)) @ (pin[-8:] @ center(t, xx)).T
    return np.quantile(abs(ratio(trial)), [0.025, 0.5, 0.975]), np.sum(abs(ratio(trial)) >= 1.0)


def extra(t, y, d, ground=None):
    from timing import DAY, ORB, orbit, phase, trig

    x, v = design(t, y, d, ground)
    a = []
    for order in range(1, 4):
        for h in range(-3, 4):
            if order == 1 and h in HS:
                continue
            a.append(
                trig(order * phase(t, H) - h * orbit(t))
                * np.sinc(d * (order / H[1] - h / ORB) / DAY)
            )
    a = np.column_stack(a)
    w = center(t, a) if ground is None else a / ground["e"][:, None]
    return regress(np.column_stack([w, x]), v)[0][-8:]


def annual(gd, tag, band, year):
    import datetime as dt

    def start(i):
        return (dt.date(i, 1, 1) - dt.date(1858, 11, 17)).days

    a = gd[tag]
    return a[
        (a["band"] == band)
        & (a["t"] >= start(year))
        & (a["t"] < start(year + 1))
        & (a["e"] > 0)
        & (a["q"] == 0)
    ]


def short_power(t, y, dt, hours=24, shift=0):
    """Refit all phases independently. The short-window RMS includes noise power."""
    seg = np.floor(t * 24 / hours - shift)
    rows = []
    for k in np.unique(seg):
        keep = seg == k
        if keep.sum() < 0.75 * hours * 3600 / dt:
            continue
        b = regress(*design(t[keep], y[keep], dt))[0]
        rows.append([t[keep].mean(), *abs(waves(b[-8:])[:2])**2])
    rows = np.asarray(rows)
    block = np.floor(rows[:, 0] / 3)

    def rms(a):
        return np.sqrt(a[:, 2].sum() / a[:, 1].sum())

    return len(rows), rms(rows), jk([rms(rows[block != k]) for k in np.unique(block)])


def delay_limit(tess):
    """S94 lower bound on spin-phase half-range for nonnegative delayed copies."""
    from timing import DAY, ORB
    period = DAY * H[1]
    # Even 2.2 solar masses makes a light crossing of the orbital separation short.
    limit = 2 * (2.2 * 1.3271244e20 * (ORB * DAY / (2*np.pi))**2)**(1/3) / 299792458
    cap = 2 * np.tan(2*np.pi * limit / period)

    def bound(beta):
        a = abs(waves(beta))
        delta = abs(a[..., 1]-a[..., 3])
        tau = period / (2*np.pi) * np.arctan(delta/(2*a[..., 0]))
        return np.stack([tau, delta-cap*a[..., 0]], axis=-1)

    t, y, d = series(tess, 94)
    b, cut = tf(t, y, d, days=3)
    halves = [bound(tf(t[k], y[k], d)[0])[0] for k in (t<t.mean(), t>=t.mean())]
    return limit, bound(b), jk(bound(cut)), halves, bound(extra(t,y,d))[0]


def cadence_test(tess):
    """Profile the S104 harmonic and its strongest reflection on two time grids."""
    from timing import DAY, ORB, trig
    from scipy.spatial import cKDTree

    t, y, d = series(tess, 104)
    u, f, _ = tess["ap104"]
    du = tess["pos104"][-1]
    pivot = t.mean()
    guess = 2 * (1 / np.sqrt(H[1]**2 + 4*H[2]*(pivot-H[0])) - 1/ORB)
    tab = []
    for center_freq in (guess, DAY/d-guess):
        grid_freq = center_freq + np.arange(-120,121)*.001
        results = []
        for tt, yy, dt in [(t,y,d), (u,f,du)]:
            gains = grid(tt, yy, dt, grid_freq, term=None)
            best = gains.argmax()
            results.extend([grid_freq[best],gains[best]])
        tab.append(results)

    # Use mutually covered times for the phasor comparison. Estimate only a
    # real throughput from the original four rapid waves, excluding the test term.
    overlap = (d+du)/(2*DAY)
    i = cKDTree(u[:,None]).query(t[:,None])[0] < overlap
    j = cKDTree(t[:,None]).query(u[:,None])[0] < overlap
    visits = [(t[i],y[i],d),(u[j],f[j],du)]
    assert np.array_equal(np.unique(t[i]//3),np.unique(u[j]//3))
    pairs = []
    for freq in (guess,tab[1][0]):
        co = []
        for tt, yy, dt in visits:
            x, v = design(tt,yy,dt)
            z = center(tt,trig((tt-pivot)*freq))*np.sinc(freq*dt/DAY)
            b, drop = coef(tt,np.column_stack([x,z]),v,n=10,days=3)
            co.append(waves(np.vstack([b,drop])))
        short, long = co
        scale = np.sum((long[:,:4]*short[:,:4].conj()).real,1)/np.sum(abs(short[:,:4])**2,1)
        predicted = scale*short[:,4]
        aligned = long[:,4]*np.exp(-1j*np.angle(predicted))
        diff = aligned.real-abs(predicted)
        pairs.append([abs(predicted[0]),abs(long[0,4]),turn(aligned[0]),diff[0],jk(diff[1:])])
    return np.array(tab), np.array(pairs)


def echo_challenge(tess, limit, knots=12, samples=21):
    """Try to reproduce S94 with arbitrary nonnegative orbital weights and short delays."""
    from scipy.optimize import nnls, minimize_scalar
    from timing import DAY, orbit, phase, trig

    t, y, dt = series(tess,94)
    eps = 2*np.pi*limit/(DAY*H[1])
    # Exact near-boundary case. Two equally bright flashes, separated by pi-2*eps,
    # delayed by opposite amounts, have a first-sideband difference of 2 sin(eps).
    sign = np.array([-1,1])
    c = np.array([np.exp(1j*sign*(eps-k*(np.pi/2-eps))).mean() for k in (0,1,-1)])
    assert np.isclose((abs(c[1])-abs(c[2]))/abs(c[0]), 2*np.sin(eps))
    # Within each real exposure integrate two spin quadratures modulated by
    # periodic triangular weights. All bins may brighten or vanish independently.
    tt = t[:,None]+dt*((np.arange(samples)+.5)/samples-.5)/DAY
    turn = orbit(tt) % 1
    spin = trig(phase(tt,H))
    def basis(j):
        w = np.maximum(0,1-knots*abs((turn-j/knots+.5)%1-.5))
        return (w[:,:,None]*spin).mean(axis=1)
    x = center(t,np.column_stack([basis(j) for j in range(knots)]))
    slow = [trig(orbit(t)*k) for k in range(1,9)]
    slow += [trig(2*phase(t,H)),trig(2*(phase(t,H)-orbit(t)))]
    u, v = center(t,np.column_stack(slow)), center(t,y)

    def predict(train):
        # Project out nuisances on the training dates only. Six-hour mean
        # removal is separate on either side of each three-day boundary.
        q = np.linalg.qr(u[train],mode="reduced")[0]
        a = x[train] - q@(q.T@x[train])
        b = v[train] - q@(q.T@v[train])
        q,r = np.linalg.qr(a,mode="reduced")
        h = q.T@b
        free = np.linalg.solve(r,h)

        def constrained(angle):
            # For this shared phase origin, every permitted phasor is a
            # nonnegative combination of the two edge directions.
            s = angle + eps*sign
            D = np.kron(np.eye(knots), np.array([np.cos(s),np.sin(s)]))
            coeff, loss = nnls(r@D,h)
            return loss,D@coeff

        angles = np.arange(64)*2*np.pi/64
        origin = min(angles,key=lambda phi:constrained(phi)[0])
        opt = minimize_scalar(lambda phi:constrained(phi)[0],
                              bounds=(origin-.1,origin+.1),method="bounded")
        fit = np.column_stack([free,constrained(opt.x)[1]])
        nuisance = np.linalg.lstsq(u[train],v[train,None]-x[train]@fit,rcond=None)[0]
        return (v[:,None]-x@fit-u@nuisance)**2

    mse = predict(np.ones(len(t),bool)).mean(axis=0)
    groups = np.floor(t/3)
    losses = np.array([predict(groups!=g)[groups==g].sum(0) for g in np.unique(groups)])
    return len(losses), int((losses[:,1]>losses[:,0]).sum()), np.diff(losses.sum(0))[0]/mse[0]


def symmetry(tess):
    """S104 phase of 2×beat relative to twice the fundamental, in cycles."""
    from timing import DAY, ORB, trig

    t, y, dt = series(tess, 104)
    main = harmonic(t, y, dt, closure=True, days=3)
    split = np.mean(window(tess, 104))
    variants = [harmonic(t[k], y[k], dt, closure=True)[0] for k in (t < split, t >= split)]
    p = tess["pdc"]
    k = np.isfinite(p)
    variants.append(harmonic(tess["t104"][k], p[k], dt, closure=True)[0])
    ft, a, b = tess["ap104"]
    for flux in (a, b):
        variants.append(harmonic(ft, flux, tess["pos104"][-1], closure=True)[0])

    # Fixed local frequencies for this sampling-alias check only.
    x, v = design(t, y, dt)
    rss = regress(x, v)[1]
    freq = 2 * (1 / np.sqrt(H[1]**2 + 4 * H[2] * (t.mean() - H[0])) - 1 / ORB)
    scores = []
    for f in (freq, DAY / dt - freq):
        w = center(t, trig((t - t[0]) * f))
        scores.append(len(v) * (1 - regress(np.column_stack([x, w]), v)[1] / rss))
    return main, variants, scores


def harmonic(t, y, dt, ground=None, *, closure=False, days=1):
    """Add twice the beat to the four-frequency fit, preserving the original estimates."""
    from timing import DAY, ORB, phase, orbit, trig

    x, v = design(t, y, dt, ground)
    a = trig(2 * (phase(t, H) - orbit(t))) * np.sinc(2 * dt * (1 / H[1] - 1 / ORB) / DAY)
    a = center(t, a) if ground is None else a / ground["e"][:, None]
    b, cuts = coef(t, np.column_stack([x, a]), v, n=10, days=days)
    if closure:
        def relative(beta):
            z = waves(beta)
            return turn(z[..., 4] / z[..., 1]**2)

        d = relative(b)
        offsets = relative(cuts) - d
        return d, jk(offsets - np.rint(offsets))
    z = complex(*b[-2:])
    return [abs(z), jk(np.linalg.norm(cuts[:, -2:], axis=1)), turn(z)]


def seasonal(gd):
    """Exploratory signed g means and fitted fast amplitudes. Equal weight per year."""
    from scipy.stats import spearmanr

    rows = []
    for year in range(2018, 2027):
        a, n = [annual(gd, tag, "g", year) for tag in ["curve", "neighbor"]]
        v = features(gfit(a)[0])
        rows.append([year, a["f"].mean(), *v[:2], n["f"].mean(), v[1]/a["f"].mean()])
    data = np.array(rows)
    return data, [np.corrcoef(data[:,1], data[:,3])[0,1],
                  spearmanr(data[:,1], data[:,3]).statistic, np.corrcoef(data[:,1], data[:,2])[0,1]]

def long_test(gd):
    """Descriptive coherence of spin + beat, allowing time-varying slow light.

    Only in this check are fast phasors held common across years of the same filter.
    """
    from scipy.linalg import block_diag
    from sectors import LINE
    from timing import DAY

    byband = []
    for filt in ["V", "g"]:
        chunks = [
            a for year in range(2014, 2027) if len(a := annual(gd, "curve", filt, year)) >= 30
        ]
        panels = []
        for a in chunks:
            x, y = design(a["t"], a["f"], 90, a)
            panels.append(np.linalg.qr(x[:, :-8], mode="reduced")[0])
        u = block_diag(*panels)
        data = np.concatenate(chunks)
        scale = data["e"]
        y = data["f"] / scale
        v = y - u @ (u.T @ y)
        t = data["t"]

        def power(c):
            x = matrix(t, c, 90, hs=(0, 1)) / scale[:, None]
            x -= u @ (u.T @ x)
            return 1 - regress(x, v)[1] / (v @ v)

        rows = []
        shift = np.arange(-250, 251) * 0.000004
        for c in (H, LINE):
            gains = np.array([power((c[0], c[1] + dx / DAY, c[2])) for dx in shift])
            rows.append((gains[len(shift) // 2], gains.max(), shift[gains.argmax()]))
        byband.append([filt, len(t), rows])
    return byband


def timing_leverage(fits):
    """Illustrative shift in the fundamental crest from the two main terms only."""
    p = np.arange(1000) / 1000
    r = np.array([ratio(b) for b in fits])
    # flux = Re[(S + B exp(i 2π orbit)) exp(-i 2π spin)]
    z = 1 + r[:, None] * np.exp(2j * np.pi * p)
    keep = (abs(z) > 0.5).all(axis=0)
    return keep.mean(), np.percentile(abs(turn(z[1, keep] / z[0, keep])) * H[1] * 86400, [50, 90])


def tess_rows(tess):
    for s in GOOD:
        t, y, d = series(tess, s)
        b, deletions = tf(t, y, d)
        a = features(b)
        e = error(b, deletions)
        cut = np.mean(window(tess, s))
        halves = np.array([features(tf(t[k], y[k], d)[0]) for k in [t < cut, t >= cut]])
        t1, w, u = tess[f"ap{s}"]
        dt = tess[f"pos{s}"][-1]
        rivals = [features(tf(t1, q, dt)[0])[8] for q in (w, u)] + [features(extra(t, y, d))[8]]
        if s == 104:
            y1 = tess["pdc"]
            k = np.isfinite(y1)
            rivals.append(features(tf(tess["t104"][k], y1[k], d)[0])[8])
        floor = max(
            e[8],
            error(*tf(t, y, d, 3))[8],
            np.ptp(halves[:, 8]) / 2,
            max(abs(a[8] - np.array(rivals))),
        )
        yield s, len(t), a, e, floor, halves[:, 8], rivals


def history(gd):
    for filt in ["V", "g"]:
        for year in range(2014, 2027):
            a = annual(gd, "curve", filt, year)
            if len(a) < 30:
                continue
            b, k = gfit(a)
            v = features(b)
            err = np.maximum(error(b, k), error(*gfit(a, days=14)))
            sub = annual(gd, "sub", filt, year)
            w = features(gfit(sub)[0]) if len(sub) > 30 else np.full(len(v), np.nan)
            yield filt, year, len(a), v, err, w
