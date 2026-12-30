"""Offline replay. Every path is relative to this study, never to the download cache."""

from hashlib import sha256
from checks import (
    ROOT,
    NSS,
    np,
    pd,
    load,
    light,
    visits,
    fitted,
    rss,
    remove,
    physical,
    blocks,
    full_search,
    rsens,
    recent,
    delta_rv,
    rv_curve,
    epoch,
    curve,
    timed,
    nss_draws,
    phase_null,
    joint_errors,
    eb_controls,
    local_match,
    methods,
)
from timing import (
    history,
    benchmark,
    cadence_injection,
    fitlaw,
    band,
    spread,
    paper_spread,
)
from orbit import skyproject
from sky import (
    short,
    plate,
    blind,
    calibrate,
    quiet_field,
    gain,
    basis,
    eccentric,
    score,
)
from alternatives import (
    old_short,
    short_profile,
    hide_fractions,
    angular_checks,
    alternative,
    period_blocks,
    profile_years,
    outer_corners,
    resampled,
    nuisance,
    clock_stress,
    B25,
)
from ground import ground_checks, within_pairs, loadground


def check(got, want, eps=0.001):
    np.testing.assert_allclose(got, want, atol=eps, rtol=0)


def rms(x):
    return np.sqrt(np.mean(x * x))


def ledger():
    f = pd.read_csv(ROOT / "frames.csv")
    assert f.file.is_unique and f.sha256.str.fullmatch("[0-9a-f]{64}").all()
    for name, k, n, raw in [("kepler", 18, 59463, 69778), ("tess", 10, 149359, 160836)]:
        d = light(name)
        a = f[f.file.str.startswith("kplr") == (name == "kepler")]
        assert len(a) == k and a.raw.sum() == raw and len(d) == n
        assert np.isfinite(d.flux).all() and np.all(np.diff(d.t) > 0)
        for r in a.itertuples():
            t = d[d.id == r.segment].t
            assert len(t) == r.used
            check([t.min(), t.max()], [r.first, r.last], 1.0e-7)
    assert (
        sha256((ROOT / "history.csv").read_bytes().replace(b"\r\n", b"\n")).hexdigest()
        == "21b92f0098240deb9b013b6d7aab9660f621d3d9330f6d14a2f4d486b46bfa55"
    )
    h = history()
    assert len(h) == 39
    for fraction, expected in [(0.5, [0.67831, 0.66768]), (1.0, [0.31877, 0.31165])]:
        b = benchmark(fraction)
        q = cadence_injection(fraction)
        assert len(b) == 15 and len(q) == 60
        check([rms(b.s2 - b.oc4), rms(q[:, -1])], expected)
        print(
            "Kepler window fraction, count, RMS, max shift error",
            fraction,
            b.n.sum(),
            rms(b.s2 - b.oc4),
            abs(q[:, -1]).max(),
        )
    n, p, _ = blind()
    assert n == 145 and abs(p - 1277) < 0.15 * 1277
    null, cut, frac, _ = calibrate()
    assert len(null) == 64 and sum(null > cut) == 4
    check([p, cut, frac], [1303.46, 0.636, 260 / 4608], 0.02)
    assert round(frac * 4608) == 260 and abs(cut - 0.63588) < 1.0e-5
    low = (quiet_field()[:, :2] < 0.1).sum(axis=0)
    check(low, [47, 3], 0)
    print("BH2 days, field threshold, recovery, quiet field", p, cut, frac, low)
    d = load("target")
    assert (
        d.source_id.unique().tolist() == ["2128318232616057856"]
        and d.transit_id.is_unique
    )
    assert len(d) == 86 and d.n.sum() == 713 and d.blend.sum() == 0
    s = visits(d)
    assert len(s) == 81 and np.allclose(s.al, s.agis_al)
    print("Field controls >= target gain at 4925 d", sum(null >= gain(s) / len(s)))
    m = pd.read_csv(ROOT / "nss_masses.csv").iloc[0]
    assert str(m.source_id) == "2128318232616057856" and m.flag == "M"
    check([m.m1, m.m2_lower, m.m2_upper], [1.164, 0.098, 1.50])
    return s


def astrometry(d, draws):
    y = d.al.to_numpy()
    null = rss(remove(plate(d), y))
    fixed = rss(remove(plate(d)[:, :4], y - skyproject(d) - d.par.to_numpy() * NSS[-1]))
    b, cost = fitted(d)
    check([null, fixed, cost], [1.004477, 0.061927, 0.059017], 1.0e-5)
    check(b[[0, 1, 3, 4, 7]], [616.288, 0.420, 0.2135, 120.828, 1.568], 0.003)
    p, v = full_search(d)
    check([p, v], [618.545, 0.903868], 0.002)
    z = period_blocks(d)
    check(z[:, 2], [0, 0, 2], 0)
    print("Gaia RSS no orbit, catalog, refit", null, fixed, cost, "refit solution", b)
    print("Circular scan best, gain, block tests [groups,gain,exceed,N]", p, v, z)
    a = blocks()
    leave = a.std(axis=0) * np.sqrt(len(a) - 1)
    check([a[:, 0].min(), a[:, 0].max(), leave[0]], [613.81, 620.72, 5.20], 0.02)
    period = [
        fitted(d[d.gate == 0])[0][0],
        fitted(d, extra=d.color.to_numpy())[0][0],
        fitted(d, weights=1 / (d.err.to_numpy() ** 2 + 0.03**2))[0][0],
    ]
    check(period, [616.36, 616.28, 615.76], 0.01)
    print("Delete year range, jackknife, gate, color, weighted", a[:, 0], leave, period)
    w = physical(NSS)
    check(w, [637.0966, 0.13002, 0.13844, 1.73976, 0.93137, 2.13586])
    mass = [physical(NSS, third=x)[2] for x in (0, 0.01, 0.02)]
    check(mass, [0.1384, 0.1581, 0.1783])
    print(
        "pc, a_12, mass, relative a, light min, K",
        w,
        "catalog sd",
        physical(draws).std(axis=0),
        "refit",
        physical(b),
        "0/1/2 percent light",
        mass,
    )
    rv = np.array([delta_rv(q) for q in draws])
    rv_del = [delta_rv(q) for q in a]
    q = np.percentile(rv, [2.5, 97.5])
    check(
        [delta_rv(NSS), *q, min(rv_del), max(rv_del)],
        [4.272, 3.187, 4.730, 3.789, 4.577],
        0.004,
    )
    print(
        "2027-09-22 to 2028-04-18, km/s",
        rv_curve(epoch("2027-09-22")),
        rv_curve(epoch("2028-04-18")),
        delta_rv(NSS),
        q,
        rv_del,
    )
    vel = rsens()
    check(vel[1, [0, 1, 4, 5]], [34, 34.85, 4.19, 5.35], 0.01)
    print("Gaia RVS N, RMS 0/+/- , scale and formal SE", vel)


def clocks(draws):
    k = curve()
    assert len(k) == 61
    for col, scale in zip(
        ["s2", "s4", "s6", "primary", "secondary"],
        [1.2091, 1.0911, 1.0033, 1.2535, 1.102],
    ):
        r = timed(k.t, k[col].to_numpy())
        check(r["scale"], scale)
        print("Kepler", col, short(r))
        if col == "s2":
            check([r["null"], r["plus"], r["minus"]], [90.2463, 59.1120, 165.2867])
    diff = timed(k.t, (k.primary - k.secondary).to_numpy() / 2)
    check([diff["scale"], diff["rho"]], [0.0758, 0.0225])
    print("Half difference", short(diff))
    jack = joint_errors(k.t, k.s2.to_numpy())
    assert min(jack[:, 4]) > 0
    check(jack[:, 1], [0.213, 0.283, 0.354])
    ans = [timed(k.t, k.s2.to_numpy(), q) for q in draws]
    sd = np.std([r["scale"] for r in ans])
    lo, hi = np.percentile([r["null"] - r["plus"] for r in ans], [2.5, 97.5])
    check([sd, lo, hi], [0.077, 27.802, 31.813], 0.003)
    print(
        "Quarter deletions [N, SE, min, max, min gain]",
        jack,
        "orbit SD and gain interval",
        sd,
        lo,
        hi,
    )
    halves = [timed(h.t, h.s2.to_numpy()) for h in (k.iloc[:30], k.iloc[30:])]
    check([h["scale"] for h in halves], [0.115, 1.984])
    print("Split at 30 bins", *[short(h) for h in halves])
    print(
        "Delay scales for linear to quartic",
        [timed(k.t, k.s2.to_numpy(), m=m)["scale"] for m in (1, 2, 3, 4)],
    )
    periods = local_match()
    check(periods[:3, 0], [600, 599, 625], 0)
    phase = phase_null(k)
    check(phase[:, 0], [9, 45, 16], 0)
    print(
        "Kepler circular fits [days, min, min at 590 d]",
        periods,
        "phase shifts [exceed, best, observed]",
        phase,
    )
    f = eb_controls()
    target = f[f.kic == 9832227].iloc[0]
    c = f[f.kic != 9832227]
    assert len(c) == 62 and target.n == 51
    cols = ["r2", "r4", "r6", "g2", "g4", "g6"]
    conf = (c[cols] > target[cols]).sum().to_numpy()
    check(conf, [1, 1, 0, 0, 0, 0], 0)
    assert c.loc[c.r2.idxmax(), "kic"] == 11612091
    print(
        "Common processing",
        target.to_dict(),
        "exceedances",
        conf,
        "best other",
        c.loc[c.r2.idxmax()].to_dict(),
    )
    s, t = recent()
    check(t.residual, [-9.058, -23.331, -35.039, -48.313, -54.230], 0.002)
    h = history()
    p, b, r = fitlaw(h.t, h.oc4)
    draws = spread()
    scatter = band(t.t.to_numpy(), draws).std(axis=0)
    other = methods(t.t.to_numpy())[:, -1]
    check(other, [-172.30, -153.66, -161.67, -148.01, -186.74], 0.01)
    check(scatter[-1], 5.908, 0.002)
    check(paper_spread(t.t.to_numpy())[-1], 5.433, 0.002)
    print("2019 method SD", paper_spread(t.t.to_numpy()))
    print("TESS pairs", t.round(3).to_string(index=False))
    print(
        "History refit P, RMS, scatter, five final forecasts", p, rms(r), scatter, other
    )
    within = within_pairs(s)
    print("TESS within-pair change costs 0/+/-", within)
    assert len(loadground()) == 3326
    a, m, j, se, rank, orders, cam = ground_checks()
    check(
        [m[-1], se, min(j), max(j), rank[1]], [0.045, 0.807, -0.286, 0.655, 58], 0.002
    )
    assert min(a[1:3]) > a[0]
    check(within[1], [3.403, 2.712, 4.506], 0.003)
    print(
        "Ground costs 0/+/-/free, scale, year deletions, SE, shifts, alternate fits",
        a,
        m[-1],
        j,
        se,
        rank,
        orders,
        cam,
    )
    return draws


def rivals(d, draws):
    for j, results in enumerate(angular_checks(d)):
        e = [None, B25][j]
        r = results[1]
        check(
            [v["orbit"] for v in results],
            [[3.09837, 1.67179], [0.93842, 0.71086]][j],
            0.002,
        )
        print("Long model", j, "0 / 5 percent light", *[short(a) for a in results])
        for days in (30, 180):
            sim = resampled(d, r, days=days)
            assert sim[-1] == 0 and r["gap"] > 3 * sim[2]
            print(
                "Injected signal", days, "d [blocks, median, SD, maximum, exceed]", sim
            )
        new = alternative(d, el=e)
        check(new[1], [2.232, 0.641][j], 0.01)
        print("Nonlinear cross-check", new)
    years = profile_years(d)
    assert (years > 0).all()
    gap = clock_stress(d, draws[:256])
    assert min(gap[0]) > 1.0
    q = outer_corners(d)
    worst = q[q[:, 0].argmin(), 1:]
    low = score(d, el=worst, extra=nuisance(d))["gap"]
    check(low, 0.18668, 0.002)
    print("Year gaps", years, "history stress", gap, "weakest corner", worst, low)
    print("Edge-on mass, cancellation light, twice-RSS light", hide_fractions(d))
    old = old_short(d)
    check(old[:, 1], [0.230, 0.110, 0.138])
    print("590 d [minutes, minimum mass, Kepler phase cost]", old)
    for extra in [None, np.column_stack(basis(d)), np.column_stack(eccentric(d))]:
        bound = [short_profile(d, v, extra)[:, 2].min() for v in (1.60, 0.845)]
        print("Circular short lower bounds, 1.60 and 0.845 min", bound)
        assert bound[0] > 0.21 and 0.09 < bound[1] < 0.11


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Please enable assertions.")
    d = ledger()
    draws = nss_draws()
    astrometry(d, draws)
    trials = clocks(draws)
    rivals(d, trials)
    print(
        "PASS · KIC 9832227, angular orbit, independent clocks, failed tests and forecasts"
    )
