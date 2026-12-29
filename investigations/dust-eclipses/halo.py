"""Check the astrometry, the extra width and the single-neighbour alternative."""

import numpy as np
from crossings import combine, system, visits
from scipy.optimize import least_squares
from screen import groupfit, masks, solve

RCB = "1224565824009709312"


def design(x):
    H, sky, y = system(x, acc=False)
    a = np.radians(x[:, 1])
    H = np.c_[H, x[:, 17], x[:, 16] == 0, np.sin(2 * a), np.cos(2 * a)]
    return H, sky, y


def photofit(x, model="one", use=None, extra=None):
    # Compare the total first moment of off-centre light in the two seasons.
    H, sky, y = design(x)
    dm = masks(x)[0]
    if extra is not None:
        H = np.c_[H, extra]
    s = x[:, 4]
    uv = sky * np.expm1(dm[:, None] * 0.4 * np.log(10))
    first = x[:, 0] < 57400
    if model == "two":
        uv = np.c_[uv * first[:, None], uv * ~first[:, None]]
    if model == "zero":
        uv = np.empty((len(x), 0))
    if use is None:
        use = np.ones(len(x), bool)
    A = np.c_[H, uv]
    beta = np.linalg.lstsq(A[use] / s[use, None], y[use] / s[use], rcond=None)[0]
    model = A @ beta
    residual = (y - model) / s
    return (
        beta[H.shape[1] :],
        residual[use] @ residual[use],
        y - H @ beta[: H.shape[1]],
        uv @ beta[H.shape[1] :],
        residual,
    )


def jack(a):
    return np.std(a, axis=0) * np.sqrt(len(a) - 1)


def sky_test(u, refmag, coef, floor=2.0, gates=True):
    # Post hoc, smooth absolute loss after seeing gross SM errors. No clipping.
    base, ax, y = system(u, acc=False)
    ang = np.radians(u[:, 1])
    B = np.c_[base, u[:, 17], np.sin(2 * ang), np.cos(2 * ang)]
    if gates:
        B = np.c_[B, u[:, 11] > 10]
    err = np.hypot(floor, u[:, 4])
    sky = ax * np.expm1(0.4 * np.log(10) * (u[:, 11, None] - refmag))
    t = sky @ coef

    def ls(k, off=0):
        bb = k / err[:, None]
        d = (y - off) / err
        ini = np.linalg.lstsq(bb, d, rcond=None)[0]
        fit = least_squares(
            lambda w: bb @ w - d, ini, jac=lambda w: bb.copy(), loss="soft_l1", ftol=1e-10
        )
        assert fit.success
        return fit.x, fit.cost * 2

    _, zero = ls(B)
    _, fixed = ls(B, t)
    h, g = ls(np.c_[B, t])
    j, e = ls(np.c_[B, sky])
    return np.r_[h[-1], zero - fixed, zero - g, j[-2:] * 1e3, zero - e, e]


def matched_scans(db, x, details=False):
    """Retrospective same-setup contrast, independent of the choice of flux law."""
    images = db["images"]
    idx = images[:, 0].astype(int)
    # Match class, row, gate and field. Retrospective pairing uses G alone.
    setup = np.c_[images[:, 1:3], x[idx, 16:18]]
    visit = visits(x[:, 0])
    a, b = np.triu_indices(len(idx), k=1)
    good = (visit[idx[a]] != visit[idx[b]]) & np.all(setup[a] == setup[b], axis=1)
    i, j = idx[a[good]], idx[b[good]]
    g = x[:, 11]
    pair = np.argmin(abs(g[i] - g[j]))
    lo, hi = i[pair], j[pair]
    image_class = images[a[good][pair], 1]
    H, sky, y = design(x)
    ref = masks(x)[1]
    sem = np.floor((x[:, 0] - 57936.875) / 182.625)

    def residual(train, data=y):
        h = H[:, :5] / x[:, 4, None]
        beta, _, rank, _ = np.linalg.lstsq(h[train], data[train] / x[train, 4], rcond=None)
        assert rank == 5
        return data - H[:, :5] @ beta

    r = residual(ref)
    d = r[hi] - r[lo]
    if details:
        print("Eligible equal-setup pairs (indices, G difference, AL difference in mas)")
        print(np.c_[i, j, g[j] - g[i], r[j] - r[i]])
    diff = sky[hi] - sky[lo]
    direction = np.degrees(np.arctan2(diff[1], diff[0]))
    projection = d / np.linalg.norm(diff)  # only for a constant sky displacement
    leave = [residual(ref & (sem != k)) for k in np.unique(sem[ref])]
    delta = np.array([q[hi] - q[lo] for q in leave])
    raw = residual(ref, x[:, 3])
    print(
        "Nearest pair, AL residuals (mas), difference, formal scale, plate JK, no colour",
        lo,
        hi,
        r[lo],
        r[hi],
        d,
        np.hypot(x[hi, 4], x[lo, 4]),
        jack(delta),
        raw[hi] - raw[lo],
    )
    print(
        "Common vector component (mas), PA (deg), either-epoch geometric scale",
        projection,
        direction,
        d / 2,
    )
    # Different field, no CCD-row cut. Avoid reusing even the transits of the closest pair.
    other = idx[
        (images[:, 1] == image_class)
        & (x[idx, 17] != x[lo, 17])
        & (x[idx, 16] == x[lo, 16])
        & (abs(g[idx] - 12.85) < 0.05)
    ]
    early, late = (other[visit[other] == visit[k]] for k in (lo, hi))
    alt = np.median(r[late]) - np.median(r[early])
    sm = combine(db["sm"], floor=0)
    m = np.array([lo, hi])
    pos = np.argmin(abs(sm[:, 0, None] - x[m, 0]), axis=0)
    np.testing.assert_allclose(sm[pos, 0], x[m, 0], rtol=0, atol=1e-8)
    print("SM minus AF (mas) on selected pair", sm[pos, 3] - x[m, 3])
    print("Other field counts and AL difference", len(early), len(late), alt)
    scale = np.expm1(0.4 * np.log(10) * (12.85 - np.percentile(g, 10)))
    east = np.array([photofit(x, use=sem != k)[0][1] * scale for k in np.unique(sem)])
    print(
        "One-vector east at G=12.85 (mas), semester deletions min/max/JK",
        east.min(),
        east.max(),
        jack(east),
    )
    daily = [np.median(r[(abs(x[:, 0] - x[k, 0]) <= 1) & (x[:, 16] == x[k, 16])]) for k in (lo, hi)]
    return [
        len(i),
        lo,
        hi,
        d,
        projection,
        direction,
        alt,
        east.min(),
        east.max(),
        jack(east),
        daily[1] - daily[0],
        jack(delta),
    ]


def field_checks(db, x, lo, hi, details=False):
    """Same dates as the matched pair, all 16 pre-existing comparison stars."""
    rows = []
    times = x[[lo, hi], 0]
    a = db["ref_ast"]
    for k in range(len(db["ref_ids"])):
        t, angle, pf, raw, err, y, gate, field = a[a[:, 0] == k, 1:].T
        diff = abs(t[:, None] - times)
        keep = diff.min(axis=1) > 1
        unit = np.c_[np.cos(np.radians(angle)), np.sin(np.radians(angle))]
        A = np.c_[unit, unit * ((t - 57936.875) / 365.25)[:, None], pf]
        beta, _, rank, _ = np.linalg.lstsq(
            (A / err[:, None])[keep], (np.c_[y, raw] / err[:, None])[keep], rcond=None
        )
        assert rank == 5
        r = np.c_[y, raw] - A @ beta
        held = ~keep & (gate == x[lo, 16])
        exact = held & (field == x[lo, 17])
        row = [k, keep.sum()]
        for sel, width in [(held, 1), (exact, 0.002)]:
            for column in diff.T:
                u = r[sel & (column <= width)]
                row.extend(np.median(u, axis=0) if u.size else [np.nan, np.nan])
        rows.append(row)
    a = np.array(rows)
    if details:
        print("Field star index, training count, visit residuals and exact field residuals", a)
    result = []
    for j in (2, 3, 6, 7):
        r = a[:, [j, j + 2]]
        both = np.isfinite(r).all(axis=1)
        d = np.diff(r[both], axis=1).ravel()
        result.append([*np.isfinite(r).sum(axis=0), both.sum(), d.min(), d.max()])
        print(
            "Controls per visit, paired, range along scan, paired differences",
            np.isfinite(r).sum(axis=0),
            both.sum(),
            np.nanmin(r),
            np.nanmax(r),
            d,
        )
    return np.asarray(result), a[:, [2, 4]]


def detector_checks(db, x, y):
    """Identical plate and errors. The nuisance rivals shift along scan, not on sky."""
    dm = masks(x)[0]
    gate = x[:, 16, None] == np.unique(x[:, 16])
    jumps = x[:, 11, None] > np.array([7, 8, 10, 12, 13])
    images = db["images"]
    idx = images[:, 0].astype(int)
    cls = np.zeros((len(x), 2))
    cls[idx] = images[:, 1, None] == [1, 2]
    scale = np.expm1(0.4 * np.log(10) * (12.85 - np.percentile(x[:, 11], 10)))
    out = []
    for label, extra in [
        ("plate", None),
        ("gate + field", np.c_[gate, gate * x[:, 17, None]]),
        ("steps + field", np.c_[jumps, jumps * x[:, 17, None]]),
        ("inverse flux", np.expm1(0.4 * np.log(10) * dm)[:, None]),
        ("image class + field", np.c_[cls, cls * x[:, 17, None]]),
    ]:
        no = photofit(x, "zero", extra=extra)[1]
        b, yes, *_ = photofit(x, extra=extra)
        out.append([no, yes, scale * b[1]])
        print(label, "without / with sky chi, east mas at 12.85", *out[-1])
    for k in (2, 1):
        j = idx[images[:, 1] == k]
        offsets = medians(y[j], visits(x[:, 0])[j])
        print("window class", k, "day medians", offsets)
        assert offsets.min() < -4 and offsets.max() > 4
    return np.asarray(out)


def astrometry(db, details=False):
    z = db[RCB]
    x = combine(z, floor=0.5)
    dm, ref, deep, days, hold = masks(x)
    v = visits(x[:, 0])
    coef, score, *_ = photofit(x)
    dual, c2, *_ = photofit(x, "two")
    year = x[:, 0] < 57400
    err = np.array([photofit(x, "two", v != i)[0] for i in np.unique(v)])
    jk = jack(err)
    # Agnostic about which year is better. Test each against the other.
    print("AF constant / two moments (microarcsec), chi2", coef * 1000, dual * 1000, score, c2)
    print("Visit jackknife, difference", jk * 1e3, jack(err[:, :2] - err[:, 2:]) * 1000)
    if details:
        print(
            "G10, deep P95 colour correction, maximum, reference maximum",
            np.percentile(x[:, 11], 10),
            np.percentile(abs(design(x)[0][deep, 5]), 95),
            max(abs(design(x)[0][deep, 5])),
            max(abs(design(x)[0][ref, 5])),
        )
        for accepted in [False, True]:
            xx = combine(z, accepted=accepted, floor=0.5)
            dc = photofit(xx, "two")[0]
            print(
                "AGIS only?",
                accepted,
                "components at G=12.85",
                dc * np.expm1(0.4 * np.log(10) * (12.85 - np.percentile(xx[:, 11], 10))),
            )
        print("One day deleted, range", 1e3 * err.min(0), 1e3 * err.max(0))
        for mode in ["ordinary", "extended", "nominal", "raw", "plain"]:
            for accepted, floor in [(False, 0.5), (False, 0.8), (True, 0.5)]:
                y = combine(z, accepted=accepted, floor=floor)
                f = solve(y, "blend", mode)
                print(
                    mode,
                    accepted,
                    floor,
                    len(y),
                    *[
                        round(float(f[k]), 5)
                        for k in ["axis", "pa", "gain", "flips", "test_gain", "semester"]
                    ],
                )
        for test in [
            x[:, 17] == 0,
            x[:, 17] == 1,
            np.isfinite(x[:, 12]),
            ref | deep,
            deep,
            year | ~deep,
            ~year | ~deep,
        ]:
            b, c, _, _, rr = photofit(x, use=test)
            if (test & year & deep).any() and (test & ~year & deep).any():
                print("two season subset", photofit(x, "two", use=test)[0] * 1000)
            print("restricted plate", test.sum(), b * 1000, c, rr[~test] @ rr[~test])
        t = (x[:, 0] - 57936.875) / 1000
        H, S, y = design(x)
        gate = x[:, 16, None] == np.unique(x[:, 16])
        regime = x[:, 11, None] > np.array([7, 8, 10, 12, 13])
        for alt in [
            np.c_[gate, gate * x[:, 17, None]],
            np.c_[regime, regime * x[:, 17, None]],
            np.c_[S * t[:, None] ** 2, H[:, 5] * t, H[:, 5] * x[:, 17]],
            np.c_[deep * x[:, 5], deep * x[:, 17], deep * t, deep * x[:, 4]],
        ]:
            print(
                "extra nuisance, zero/one/two",
                photofit(x, "zero", extra=alt)[1],
                *[photofit(x, k, extra=alt)[:2] for k in ["one", "two"]],
            )
        for kind in ["one", "two"]:
            scores = []
            for i in days:
                a = v == i
                rr = photofit(x, kind, use=~a)[4][a]
                scores.append(rr @ rr)
            print("held day chi2", kind, np.round(scores, 1), sum(scores))
    sm = combine(db["sm"], floor=0)
    assert np.allclose(sm[:, 0], x[:, 0], rtol=0, atol=1.0e-5)
    base = np.percentile(x[:, 11], 10)
    smcheck = sky_test(sm, base, coef)
    deletion = np.array([sky_test(sm[v != i], base, coef) for i in np.unique(v)])
    print("SM robust results", smcheck, "day errors", jack(deletion))
    u = combine(db["sm"], floor=0.5)
    b, _, c, _, r, Z, _ = groupfit(u, np.expm1(dm * 0.4 * np.log(10)))
    p = Z @ coef
    print(
        "SM least squares fixed gain, ratio, vector, free chi2",
        (2 * r - p) @ p,
        r @ p / (p @ p),
        b,
        c,
    )
    if details:
        for scale in [1, 2, 5]:
            for cut in [False, True]:
                print("SM sensitivity", scale, cut, sky_test(sm, base, coef, scale, cut))
        for mask in [deep | ref, deep, year | ~deep, ~year | ~deep]:
            print("SM subset", sum(mask), sky_test(sm[mask], base, coef))
    return x, coef, dual, smcheck, jk


def medians(a, lab):
    return np.array([np.median(a[lab == j], axis=0) for j in np.unique(lab)])


def hubble(db):
    h = db["hst"]
    # Detector counts for the short PC exposures through radius 10 px.
    a = h[(h[:, 2] == 10) & (h[:, 3] == 1) & (h[:, 1] == 1)]
    fl = a[:, 8] * a[:, 5] / a[:, 4]
    b = db["band"]
    allowable = np.min(fl * b[:, 1:], axis=1)
    ceiling = -2.5 * np.log10(allowable.max())
    print("HST maximum stellar light G proxy", ceiling, b[allowable.argmax(), 0])
    out = []
    for j, ref in [(1, [2, 6, 8, 9]), (3, [4, 5, 7])]:
        alternatives = []
        for R in [5, 7, 10]:
            for clean in [1, 0]:
                f = h[(h[:, 2] == R) & (h[:, 3] == clean)]
                v = f[f[:, 0] == j, 9:12][0]
                ctrl = f[np.isin(f[:, 0], ref), 9:12]
                alternatives.extend(v / ctrl)
                if R == 7 and clean:
                    ratio = v / np.median(ctrl, 0)
        lo = np.min(alternatives, axis=0)
        hi = np.max(alternatives, axis=0)
        print("PC short exposure", j, ratio, lo, hi)
        out.append([ratio, lo, hi])
    return np.array(out), ceiling


def widths(db, x, coef, details=False):
    # Compare to control-star medians at matched dates, window class and FoV.
    # A single reference observed many times does not gain extra weight.
    w = db["images"]
    ix = w[:, 0].astype(int)
    a = x[ix]
    c = db["ref"]
    sel = []
    null = []
    for k, row in enumerate(a):
        match = (np.abs(c[:, 1] - row[0]) <= 1) & (c[:, 2] == w[k, 1]) & (c[:, 3] == row[17])
        block = c[match]
        controls = medians(block[:, -3:], block[:, 0])
        assert len(controls) >= 3
        sel.append(np.median(controls, 0))
        for j in np.unique(block[:, 0]):
            rest = block[block[:, 0] != j]
            null.append(
                [
                    j,
                    row[0],
                    np.median(block[block[:, 0] == j, -2])
                    / np.median(medians(rest[:, -2], rest[:, 0])),
                ]
            )
    null = np.unique(np.array(null), axis=0)
    vis = w[:, -3:] / np.array(sel)
    days = visits(a[:, 0])
    by_day = medians(vis, days)
    central = np.median(by_day, 0)

    # Equivalent Gaussian FWHM. Neither a deconvolved image nor a shell radius.
    def fwhm(v):
        return (
            2.35482
            * np.sqrt(-2 * np.log(np.minimum(v, 1)))
            * 18
            * 58.93
            / (2 * np.pi * np.arange(2, 5))
        )

    print("MTF by day", by_day[:, 1])
    print(
        "MTF median, equivalent widths, min/max",
        central,
        fwhm(central),
        fwhm(by_day).min(0),
        fwhm(by_day).max(0),
    )
    ids = medians(c[:, -2], c[:, 0])
    print(
        "controls",
        len(c),
        ids.min(),
        ids.max(),
        np.percentile(null[:, 2], [0, 5, 50, 95, 100]),
        len(null),
    )
    # Use a floor no smaller than 2%, and the actual inter-visit spread if larger.
    noise = max(0.02, float(np.std(null[:, 2], ddof=1)), float(np.std(by_day[:, 1], ddof=1)))
    jk = jack([np.median(np.delete(by_day, i, axis=0), 0) for i in range(len(by_day))])
    print("MTF day scatter, jackknife", noise, jk)
    pc, cap = hubble(db)
    # Fixed point + fading point. The photocentre fixes rho * fraction
    # at the bright reference. Evaluate the exact pair visibility, not
    # the small-separation expansion. One comparison per visit group.
    norm = np.linalg.norm(coef)
    project = np.c_[np.cos(np.radians(a[:, 1])), np.sin(np.radians(a[:, 1]))] @ coef / norm
    base = np.percentile(x[:, 11], 10)
    rel = 10 ** (0.4 * (a[:, 11] - base))
    rho0 = norm * 10 ** (0.4 * (cap - base))
    grid = np.arange(np.ceil(rel.max() * norm), 300.01, 0.25)

    def pair(rho):
        frac = norm * rel / rho
        return np.sqrt(
            1 - 4 * frac * (1 - frac) * np.sin(np.pi * rho * project / (6 * w[:, 4])) ** 2
        )

    def cost(theory):
        v = vis[:, 1, None] if np.ndim(theory) == 2 else vis[:, 1]
        return np.sum((medians(v - theory, days) / noise) ** 2, axis=0)

    chi = cost(pair(grid[:, None]).T)
    best = grid[chi.argmin()]
    print(
        "trial range, best pair, score",
        grid.min(),
        grid.max(),
        best,
        chi.min(),
        "single",
        cost(1.0),
        "common width",
        cost(central[1]),
    )
    print("HST minimum separation, nominal and 0.5 mag brighter", rho0, rho0 * 10 ** (-0.2))
    if details:
        print("HST cap scores", chi[grid >= rho0].min(), chi[grid >= rho0 * 10 ** (-0.2)].min())
        print("perp", vis[abs(project) < 0.03, 1], pair(best)[abs(project) < 0.03])
        print(
            "Field / class tests",
            [
                (j, np.median(vis[mask, 1]))
                for j, mask in enumerate([a[:, 17] == 0, a[:, 17] == 1, w[:, 1] == 1, w[:, 1] == 2])
            ],
        )
        print("without local correction", np.median(medians(w[:, -3:], days), 0))
        print("Control lower tail", sum(null[:, 2] <= central[1]), len(null))
    return ix, vis, pair(best), central, fwhm(central), pc, noise, days, cap


def skew_test(x, w, c, coef, vis, days, cap):
    # DFT sign follows increasing along-scan coordinate. Translation cancels
    # from arg(F2^2 * conjugate(F4)). No absolute Gaia positions enter here.
    a = x[w[:, 0].astype(int)]
    rel = 10 ** (0.4 * (a[:, 11] - np.percentile(x[:, 11], 10)))
    angle = np.radians(a[:, 1])
    phase = w[:, -4].copy()
    controls = []
    for k, row in enumerate(a):
        m = (abs(c[:, 1] - row[0]) <= 1) & (c[:, 2] == w[k, 1]) & (c[:, 3] == row[17])
        u = medians(c[m, -4], c[m, 0])
        phase[k] -= np.median(u)
        controls.extend(u - np.median(u))
    # Use equal total weight per day. Keep a generous scale of 0.03
    # for visibility and 0.02 rad for phase. These correlated image
    # diagnostics do not provide a calibrated model probability.
    groups, counts = np.unique(days, return_counts=True)
    weight = 1 / (len(groups) * counts[days])
    norm = np.linalg.norm(coef)
    axis = np.degrees(np.arctan2(coef[1], coef[0]))

    def pair(sep, theta, light):
        f = light * rel
        t = -2j * np.pi * sep * np.cos(angle - np.radians(theta)) / (18 * w[:, 4])
        y = 1 - f[:, None] + f[:, None] * np.exp(t[:, None] * np.arange(2, 5))
        return np.abs(y), np.angle(y[:, 0] ** 2 * np.conj(y[:, 2]))

    def loss(m, sk):
        d = np.sqrt(weight @ ((vis - m) ** 2))
        e = np.sqrt(weight @ np.angle(np.exp(1j * (phase - sk))) ** 2)
        return np.r_[d, e, np.mean((d / 0.03) ** 2) + (e / 0.02) ** 2]

    grid = np.arange(np.ceil(norm * max(rel)), 300.01, 0.25)
    scores = np.array([loss(*pair(r, axis, norm / r)) for r in grid])
    best = grid[scores[:, -1].argmin()]
    from scipy.optimize import differential_evolution

    def cost(params):
        rho, pa, frac = params
        return loss(*pair(rho, pa, frac / max(rel)))[-1]

    opt = differential_evolution(cost, [(1, 300), (0, 360), (0, 1)], seed=57123, tol=1.0e-8)
    assert opt.success
    rho, pa, frac = opt.x
    print("Phase control scatter", np.std(controls), "day phase", medians(phase, days))
    print(
        "RMS width 2/3/4, phase and descriptive cost: extended symmetric",
        loss(np.median(medians(vis, days), axis=0), 0),
    )
    print("locked pair", best, loss(*pair(best, axis, norm / best)))
    print("free pair", opt.x, loss(*pair(rho, pa, frac / max(rel))))
    for limit in [cap - 0.5, cap]:
        fit = differential_evolution(
            cost,
            [(1, 300), (0, 360), (0, 10 ** (0.4 * (max(a[:, 11]) - limit)))],
            seed=57123,
            tol=1.0e-8,
        )
        assert fit.success
        print("Pair with G limit", limit, fit.x, fit.fun)
    print(
        "Best free companion G, implied microarcsec",
        max(a[:, 11]) - 2.5 * np.log10(frac),
        rho * frac / max(rel) * 1000,
    )
    print("191 mas phases", medians(pair(191.25, axis, norm / 191.25)[1], days))
    print("width/phase best separate", grid[np.argmin(scores[:, :4], axis=0)])
    rivals = [
        pair(191.25, axis, norm / 191.25),
        pair(best, axis, norm / best),
        pair(rho, pa, frac / max(rel)),
    ]
    return phase, [(m[:, 1], p) for m, p in rivals], opt.x


def forecasts(x):
    dm, ref, deep, days, h = masks(x)
    H, sky, y = design(x)
    s = x[:, 4]

    def pred(A, train):
        return A @ np.linalg.lstsq(A[train] / s[train, None], y[train] / s[train], rcond=None)[0]

    step = pred(np.c_[H, sky * deep[:, None]], (deep | ref) & ~h)
    blend = pred(np.c_[H, sky * np.expm1(dm[:, None] * 0.4 * np.log(10))], ~h)
    zero = pred(H, ~h)
    base = pred(H[:, :5], ref)
    # Null plate and no-shift reference are different. The reference only
    # subtracts position, motion and parallax on the bright crossings.
    score = lambda model: np.sum((((model - y) / s)[deep & h]) ** 2)
    assert abs(score(zero) - score(blend) - 579.742) < 0.002
    print("Forecast chi2 (step / inverse flux / its null)", score(step), score(blend), score(zero))
    print(
        "Bright-only baseline, deep visit projected offsets",
        medians((y - base)[deep], visits(x[:, 0])[deep]),
    )
    return y - base, step - base, blend - base
