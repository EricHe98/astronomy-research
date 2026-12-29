"""Independent check from the ordering and relative speeds of both passages."""

from motion import velocity, fit, centers, T0, DEG, Y, mean, np, least_squares
from eclipses import REF, H, timings, residuals, etv
from occult import arrival, occultation
from reserve import test, CHEOPS_SPEED
from front import primary


def fronts(d, ap="DEFAULT", **kw):
    return {
        label: primary(
            d["k"] if label[0] == "K" else d["ch" + label[1] + ap], label, **kw
        )[0]
        for label in ["K1", "K2", "C3", "C5"]
    }


def events(d, p):
    a = timings(d["k"])
    cc = centers(p, 2060, 2140)
    mask = np.min(abs(a[:, 1, None] - cc[:, 0]), 1) < 0.84
    m, r, z, b = residuals(a, p, mask)
    out = fronts(d)
    for j, (t, z, v) in enumerate(cc[::2]):
        ref = arrival(t, REF) + etv(t, p) + np.polyval(b[::-1], t - a[:, 1].mean())
        out["Kback" + str(j)] = min(
            (
                occultation(d["k"], t, ref + rev, impact=0.01257 * -z, speed=0.15)
                for rev in [0, H]
            ),
            key=lambda q: q[1],
        )
    # 04 lacks the exit. Use eclipse phasing from CHEOPS 02, and enlarge both errors.
    t = 5287.08
    obs = timings(d["ch2DEFAULT"])
    ref = REF + 3963 * H + np.nanmean(obs[:, 2])
    out["C4"] = min(
        (
            occultation(
                d["ch4DEFAULT"],
                t,
                ref + rev,
                degree=3,
                speed=0.22,
                impact=0.011,
                span=1.05,
            )
            for rev in [0, H]
        ),
        key=lambda q: q[1],
    )
    out["T"] = test(d["tess"], p)[0]
    ledger = []
    for k, model in out.items():
        tc, v = model[0][:2]
        back = k.startswith("Kback") or k in ("T", "C4")
        ledger.append(
            [
                tc,
                v if back else -v,
                0.06 if k == "C4" else (0.03 if k in ("K1", "K2") else 0.04),
                0.023 if k == "C4" else 0.017,
            ]
        )
    return np.array(sorted(ledger)), out


def cycles(t):
    return np.rint((t - T0) * 2 / 33.87).astype(int)


def continuous(p, n):
    # Absolute eclipse times for prescribed half-cycle counts. Permit period drift.
    sid, w, e, rate, epoch, drift = p
    w = w * DEG
    g = rate * DEG / Y
    L0 = w + mean(np.pi / 2 - w, e)
    dt = n * sid / 2.0
    sign = (-1.0) ** n
    for _ in range(9):
        f = np.pi / 2 + n * np.pi - w - g * dt
        E = f - 2 * np.arctan2(e * np.sin(f), 1 + np.sqrt(1 - e * e) + e * np.cos(f))
        delta = E - f - e * np.sin(E)
        dt = sid / (2 * np.pi) * (
            np.pi / 2 + n * np.pi + delta - L0
        ) + 0.5 * drift * dt**2 / (sid * Y)
    u = 1 + sign * e * np.sin(w + g * dt)
    v = (2 * np.pi / sid * (1 - drift * dt / (Y * sid)) - g) * u / np.sqrt(
        1 - e * e
    ) + g * (1 - e * e) / u
    return dt + epoch, -sign * v


def alternative(ev, rate=None, drift=False, slip=(0, 0), use_speed=True, initial=9.6):
    tm, vm, st, sv = ev.T
    n = cycles(tm)
    n = n + np.where(
        (tm > 5000) & (tm < 5500), slip[0] * 2, np.where(tm > 5500, slip[1] * 2, 0)
    )
    p = np.array([33.87, 128.0, 0.26, initial, T0, 0.0])
    active = np.array([True] * 3 + [rate is None, True, drift])
    if rate is not None:
        p[3] = rate

    def fn(x):
        p[active] = x
        t, v = continuous(p, n)
        return np.r_[(t - tm) / st, (v - vm) / sv] if use_speed else (t - tm) / st

    lo = np.array([32.5, 0.0, 0.01, -45.0, T0 - 1.0, -0.1])
    hi = np.array([35.2, 270.0, 0.7, 45.0, T0 + 1.0, 0.1])
    res = least_squares(
        fn, p[active], bounds=(lo[active], hi[active]), x_scale="jac", max_nfev=500
    )
    assert res.success
    p[active] = res.x
    return 2 * res.cost, p


def rivals(ev):
    rates = np.arange(-15, 25.01, 1.0)
    chi = np.array([alternative(ev, r)[0] for r in rates])
    print(
        "rate scan",
        list(zip(rates.astype(int).tolist()[::5], chi.round(1).tolist()[::5])),
    )
    print("competitive", rates[chi < min(chi) + 9])
    for a in [-1, 0, 1]:
        for b in [-1, 0, 1]:
            if not (a or b):
                continue
            tm = ev[:, 0]
            n = cycles(tm) + 2 * np.where(
                (tm > 5000) & (tm < 5500), a, np.where(tm > 5500, b, 0)
            )
            # Adjacent-cycle screen with K2 shape held fixed. Optimize the sidereal
            # period for each rate rather than letting a root finder change cycle.
            from scipy.optimize import minimize_scalar

            def score(P):
                pp = [P, 127.63, 0.2652, r, T0, 0]
                return np.sum(((continuous(pp, n)[0] - tm) / ev[:, 2]) ** 2)

            best = np.inf
            for r in rates:
                sol = minimize_scalar(score, bounds=(33.15, 34.6), method="bounded")
                assert sol.success
                best = min(best, sol.fun)
            print("cycle slips", a, b, round(best, 2))
    for s in [0, None]:
        for d in [False, True]:
            c, q = alternative(ev, rate=s, drift=d)
            print("fixed rate", s, "drifting", d, round(c, 3), q.round(5))
    print(
        "only times",
        [
            (round(c, 2), round(q[3], 2))
            for c, q in [alternative(ev, rate=s, use_speed=False) for s in [0, None]]
        ],
    )


def blends(rv, sky, p):
    # First-order shift of a broad-line velocity peak by an unresolved pair.
    t = rv[:, 0]
    dv = -velocity(t, p) + p[6]
    cm = dv * (1 + 1 / 1.342)
    phase = (t - REF - etv(t, p)) * np.pi / H
    for sigma in (40, 80):
        trials = []
        for off in np.arange(0, np.pi, 0.25 * np.pi):
            delta = cm[:, None] + np.sin(phase + off)[:, None] * np.array(
                [-110.2, 115.0]
            )
            u = rv.copy()
            u[:, 1] -= 0.1 * np.mean(
                delta * np.exp(-0.5 * (delta / sigma) ** 2), axis=1
            )
            c, x, _ = fit(u, sky)
            trials.append([x[3], fit(u, sky, 0)[0] - c])
        print("blending", sigma, np.array(trials).round(3).tolist())


def stress(d, p, p0):
    from reserve import inner, gain
    from reserve import locate
    from eclipses import timings

    t = d["tess"]
    a = timings(t)
    ok = np.isfinite(a[:, 2]) & (a[:, 1] < 5964.1) & (abs(a[:, 1] - 5951.75) >= 1)
    straight = arrival(5965.0, REF) + np.polyval(
        np.polyfit(a[ok, 1] - 5965, a[ok, 2], 1), 0
    )
    for ref in (inner(t, p0)[0], straight):
        vals = [
            occultation(t, locate(t), ref + rev, speed=vv, impact=0.012)
            for rev in (0, H)
            for vv in (0.15, 0.227)
        ]
        best = min(vals, key=lambda v: v[1])
        print("TESS alternative inner clock", ref, best[0][:2], best[1])
    for model in [p, p0]:
        ref, _, r, z = inner(d["tess"], model)
        # Recenter locally and test the initial development speeds.
        for case in ["K1", "K2", "C3", "C5"]:
            ct = {"K1": 2090, "K2": 2124, "C3": 5241, "C5": 5275}[case]
            frontspeed = abs(centers(model, ct - 2, ct + 2)[0, 2])
            b, _ = primary(
                d["k"] if case[0] == "K" else d["ch" + case[1] + "DEFAULT"],
                case,
                speed=frontspeed,
            )
            print(case, round(model[3], 3), round(frontspeed, 4), round(b[1] * 1000, 3))
        for half in [0, H]:
            b = occultation(
                d["tess"],
                5965.1,
                ref + half,
                speed=centers(model)[-1, 2],
                impact=0.012,
                free=False,
            )
            print("speed fixed", round(model[3], 3), half, round(b[1] * 1000, 3))
    for tag, frozen in zip(("turning", "fixed"), CHEOPS_SPEED):
        for case, v in zip(("C3", "C5"), frozen):
            m, _ = primary(d["ch" + case[1] + "DEFAULT"], case, speed=v)
            expected = {
                "turning": {"C3": 6.17, "C5": 6.76},
                "fixed": {"C3": 22.51, "C5": 39.51},
            }
            assert abs(m[1] * 1000 - expected[tag][case]) < 0.2
            print(
                "Updated CHEOPS shape RMS (ppt)",
                case,
                tag,
                v,
                m[1] * 1000,
            )
    for case in [
        {"c": 5965.10},
        {"c": 5965.10, "span": 0.65, "degree": 3},
        {"c": 5965.10, "span": 0.90, "degree": 4},
        {"degree": 4},
        {"degree": 6},
        {"q": 0.995},
        {"size": 1.03},
        {"size": 0.97},
        {"node": 3, "inc": 91.1},
        {"node": -3, "inc": 87.9},
        {"ld": 0.5},
        {"ld": 0.95},
        {"ratio": 1.07},
        {"ratio": 0.85},
    ]:
        b, tr = test(d["tess"], p, **case)
        print(case, b[0].round(6), round(b[1] * 1000, 3), round(gain(b[0], p, p0), 2))
    for case in [
        {"ap": "R30"},
        {"node": 2, "inc": 90.5},
        {"node": -3},
        {"q": 0.995},
        {"ld": 0.55},
        {"size": 1.03},
        {"size": 0.97},
        {"degree": 3},
    ]:
        fc = fronts(d, **case)
        print(
            "foreground",
            case,
            [
                (k, round(float(r[0][1]), 4), round(float(r[1]) * 1000, 2))
                for k, r in fc.items()
            ],
            flush=True,
        )


def blocks(rv, sky, ev):
    # A calibration shift is shared by an instrument and eclipse direction.
    # For Gaia delete one whole yearly block (all scans and RVs together).
    years = np.arange(6)
    out = []
    for year in years:

        def keep(d):
            return d[np.floor((d[:, 0] - 2060) / 365.25) != year]

        out.append(fit(keep(rv), keep(sky), k2=False, events=ev)[1][3])
    print("Year deletions", np.round(out, 3), "jk", np.std(out) * np.sqrt(len(out) - 1))
    ci = np.select([ev[:, 0] < 3000, ev[:, 0] < 5500], [0, 1], 2)
    for k in range(3):
        print("drop campaign", k, fit(rv, sky, k2=False, events=ev[ci != k])[1][3])
    groups = np.unique(ci * 2 + (ev[:, 1] > 0), return_inverse=True)[1]
    rates = []
    for j in np.unique(groups):
        for par in [0, 1]:
            pm = []
            for sg in [1, -1]:
                z = ev.copy()
                ii = groups == j
                z[ii, par] += sg * z[ii, par + 2]
                pm.append(fit(rv, sky, k2=False, events=z)[1][3])
            rates.append((pm[0] - pm[1]) / 2)
    print(
        "Coherent timing/velocity sensitivity",
        np.linalg.norm(rates),
        np.round(rates, 3),
    )
