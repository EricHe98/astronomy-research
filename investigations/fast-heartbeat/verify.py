"""Offline checks from reduced photometry, detector Fourier images and survey trials."""

from pathlib import Path
import numpy as np
import argparse
import gaia
import ground
import waves
from beat import beat
from locate import anchors
from spatial import PER, F, find, phase
from calibrate import OLD

HERE = Path(__file__).resolve().parent


def load(name):
    with np.load(HERE / name, allow_pickle=False) as archive:
        return dict(archive)


def close(a, b, limit=0.0001):
    np.testing.assert_allclose(a, b, rtol=0, atol=limit)


def maps(d, S, k):
    j = np.isin(d["sector"], S)
    if k == 8:
        j &= d["trough"]
    return [
        dict(xy=d["xy"][i], ok=d["ok"][i], weight=d["weight"][i], m=d["signals"][i])
        for i in np.flatnonzero(j)
    ]


def collapsed(d, S):
    mask = np.isin(d["sector"], S)
    z = np.average(d["center"][mask], axis=0, weights=d["weight"][mask])
    value = np.linalg.norm(z, axis=1)
    return value[:2], np.percentile(value[2:].reshape(2, -1), [50, 95, 100], axis=1)


def transfer(d, year, key):
    mask = np.isin(sum(OLD, []), OLD[year])
    return np.linalg.norm(
        np.average(d["trial_" + key][mask], axis=0, weights=d["trial_weight"][mask]),
        axis=-2,
    )


def camera(d):
    assert sum(d["nraw"]) == 293693
    assert len(d["hashes"]) == len(set(d["hashes"])) == 43
    x, y = d["positions"][:, :2].T
    on = (x >= 45) & (x <= 2092) & (y >= 1) & (y <= 2048)
    assert set(d["sectors"][~on]) == waves.EDGES
    assert list(d["sectors"][on]) == sum(waves.SEASONS, [])
    assert d["n"][np.isin(d["sector"], d["sectors"][on])].sum() == 247908
    assert len(d["hours"]) == 23872
    print("early blind calibration and subsequent checks, arcsec east and north")
    ref = np.vstack((anchors(), [0.47684, 0.67159]))
    for S in [d["sector"][d["season"] < 2], *waves.SEASONS]:
        xy = np.vstack([find(maps(d, S, k), [k])[0] for k in [4, 5, 8]])
        err = np.linalg.norm(xy - ref, axis=1)
        print(S[0], xy.round(2).ravel(), "max error", err.max().round(2))
        assert err.max() < 3.4
    m = maps(d, d["sector"][d["season"] < 2], 4)
    assert np.linalg.norm(find(m, [2, 4])[0] - ref[0]) > 10.5
    k = d["maxima"]
    count = (k[:, 1:] >= k[:, :1]).sum(axis=1)
    print("comparison maxima at least as strong, of 140", count)
    np.testing.assert_array_equal(count, [128, 123, 119, 93, 116])
    solo = d["individual"]
    exceeds = (solo[:, :, 1:] >= solo[:, :, :1]).sum(axis=-1)
    print("single-frequency sky tests, n=230 and double", exceeds)
    np.testing.assert_array_equal(
        exceeds, [[93, 77], [104, 111], [137, 99], [112, 40], [139, 63]]
    )
    for name in ["recovery", "early_safe"]:
        print(name, d[name].round(2))
        np.testing.assert_array_equal(d[name][:, 2], [133, 140, 140])
    for i, S in enumerate(OLD):
        z, ctrl = collapsed(d, S)
        slow, fast, test, zoom = [
            transfer(d, i, k) for k in ("slow", "fast", "test", "zoom")
        ]
        print(
            "original group",
            i,
            "fixed fundamental and overtone, 95th comparison",
            z,
            ctrl[1],
        )
        close(z, fast[:2, 0], 1e-6)
        blank = transfer(d, i, "null").reshape(2, -1, 4)
        excess = (blank >= fast[:2, None]).sum(axis=1)
        print(
            "matched and 1.2, 2, 3 pixel apertures",
            fast[:2].round(4),
            "comparison exceedances",
            excess,
        )
        np.testing.assert_array_equal(excess[:, 3], [[120, 0], [120, 33]][i])
        if i == 0:
            keep = (np.isin(sum(OLD, []), S)) & (np.array(sum(OLD, [])) != 9)
            reduced = np.linalg.norm(
                np.average(
                    d["trial_fast"][keep, 1, :, 3],
                    axis=0,
                    weights=d["trial_weight"][keep],
                )
            )
            print(
                "wide aperture overtone without S9, original control maximum",
                reduced,
                blank[1, :, 3].max(),
            )
            assert reduced < blank[1, :, 3].max()
        close(z, [[0.00894, 0.01142], [0.00287, 0.00180]][i])
        print(
            "at reported seasonal frequencies",
            fast[2:4, 0],
            "at exact harmonics",
            fast[4:, 0],
        )
        print(
            "n25 amplitude, response per ppt, injection half/full, maxima over ±.008/day"
        )
        print(slow[0], slow[0, 0] / [9.55, 4.52][i], test[:, 0, 0], zoom.max(axis=0))
        assert 0.29 < slow[0, 0] / [9.55, 4.52][i] < 0.33
        assert np.all(zoom.max(axis=0) < test[0, 0]) and test[0, 0, 0] > 0.085
    for S in waves.SEASONS:
        print("fast pair at giant, illuminated", S[0], collapsed(d, S)[0])
    assert max(d["plain"].max(), d["away"].max()) < 0.016
    print("no gradient, away from periastron", d["plain"], d["away"])


def telescope(d):
    x = d["hours"]
    out = []
    for S, a in zip(waves.SEASONS, waves.byyear(x)):
        z = waves.profile(a)
        delete, sd = waves.leaveout(a)
        dep = waves.baseline(a)
        s = waves.strength(a)
        f, n = waves.empirical(z)
        joint = ground.conditional(z, [0.70058, 0.73104, ground.F25, 1.24940])
        rival = ground.wing(z)
        print(
            "season",
            S[0],
            len(a),
            "joint, shifted, control range",
            joint.round(4),
            np.round(rival, 6),
            np.percentile(n, [50, 95, 100]),
        )
        print(
            "sector amplitudes",
            s[:, 2].round(3),
            "deletion range",
            np.percentile(np.linalg.norm(delete, axis=1), [0, 100]),
        )
        stress = [
            waves.profile(a, **p)["amp"]
            for p in [
                dict(mask=(-0.1, 0.1)),
                dict(mask=(0, 0), order=17),
                dict(channel=2),
                dict(clock=25 / PER),
            ]
        ]
        print("alternate mask, unmasked, aperture, exact 25", np.round(stress, 3))
        out.append(
            [
                len(dep),
                np.median(dep[:, 2]),
                z["amp"],
                sd,
                np.median(s[:, 2]),
                rival[2],
                joint[2],
            ]
        )
    out = np.array(out)
    print(
        "N troughs / local range / fixed / delete scale / sector median / maximum / joint",
        out.round(4),
    )
    close(out[:, 0], [9, 7, 6, 10])
    close(out[:, 1], [54.21, 52.01, 46.44, 47.69], 0.01)
    close(out[:, 2], [3.001, 1.229, 0.504, 0.150], 0.001)
    close(out[:, 3], [0.281, 0.229, 0.2345, 0.189], 0.001)
    close(out[:, 4], [2.875, 1.273, 0.876, 0.733], 0.001)
    close(out[:, 5], [3.072, 1.284, 0.510, 0.425], 0.001)
    observed, sim = waves.recovery(waves.byyear(x)[-1])
    n = (sim <= observed).sum(axis=1)
    print("random sector phases, at or below observed", observed, n)
    np.testing.assert_array_equal(n, [299, 4, 0, 0])
    tones, season, quiet = beat(x)
    print(
        "one and two fixed tones",
        tones,
        "seasonal cost",
        season,
        "no late signal cost",
        quiet,
    )
    close(
        [q["sse"] for q in tones] + [season, quiet], [78.66, 37.52, 31.28, 18.36], 0.01
    )
    close([q["late_sse"] for q in tones], [89.08, 113.10], 0.01)
    return out


def grouped_stress(a, z):
    # Vary both cluster length and origin, retaining even the sparsest resamples.
    spread = []
    for n in (2, 3, 4):
        for offset in range(n):
            rng = np.random.default_rng(241723)
            boot = []
            for r in z:
                groups = np.floor((r["cycle"] + offset) / n)
                draws = ground.resample(dict(r, cycle=groups), rng)
                boot.append(np.linalg.norm(draws, axis=1))
            diff = boot[0] - boot[1]
            spread.append(diff.std(ddof=1))
            print(
                "ground blocks, origin, SD, central 95% of differences, largest late amplitude",
                n,
                offset,
                spread[-1],
                np.percentile(diff, [2.5, 97.5]),
                boot[1].max(),
            )
    # Compare the final window to the period of the already reported decline.
    middle = ground.fit(a, ground.WINDOWS[1])
    delta = middle["amp"] - z[1]["amp"]
    scale = ground.alternate([middle, z[1]], 1)
    print("2020–22 minus late", delta, scale)
    x, y = [waves.empirical(obs)[1] for obs in z]
    observed = z[0]["amp"] - z[1]["amp"]
    print(
        "nearby frequency declines at least as large",
        sum(x - y >= observed),
        len(x),
        max(x - y),
    )
    assert np.max(x - y) < observed
    return np.array([min(spread), max(spread), delta, scale])


def ground_check(d):
    assert len(d["g0"]) == 1823 and ground.restore(d, 0).night.nunique() == 1479
    for i in range(6):
        a = ground.restore(d, i)
        if i in (0, 5):
            z = ground.stress_ground(a)
            stress = grouped_stress(a, z)
            if i == 0:
                close(stress, [0.02705, 0.05960, 0.04756, 0.03476], 0.0002)
            else:
                close(stress, [0.02622, 0.03547, 0.01872, 0.03128], 0.0002)
            for win in ground.WINDOWS:
                obs = ground.fit(a, win)
                print(
                    win, obs["count"], obs["n"], obs["amp"], obs["sd"], ground.wing(obs)
                )
            for s in [
                dict(mask=(-0.10, 0.10)),
                dict(mask=(0, 0), order=17),
                dict(order=3),
            ]:
                _, delta, sd = ground.measure(a, **s)
                print("mask sensitivity", s, delta, sd)
                assert delta > 3 * sd
            for w in z:
                print(
                    "nearby clocks",
                    ground.conditional(w, [0.70058, 0.73104, ground.F25, 1.24940]),
                )
                print(
                    "daily rivals and 25/P",
                    ground.scan(
                        w,
                        np.array(
                            [
                                ground.F25,
                                1 - ground.F25,
                                1.002738 - ground.F25,
                                1.002738 + ground.F25,
                                25 / PER,
                            ]
                        ),
                    ),
                )
        z, delta, sd = ground.measure(a)
        print(i, delta, sd, delta / sd)
        if i == 0:
            close(
                [z[0]["amp"], z[1]["amp"], delta, sd],
                [0.13942, 0.04518, 0.09424, 0.02970],
            )
            assert delta > 3 * sd and ground.wing(z[1])[2] < 0.70 * z[0]["amp"]
            assert delta < 3 * ground.alternate(z, 3)
            close(ground.alternate(z, 3), 0.03633)
        elif i == 5:
            close([delta, sd], [0.1118, 0.0265])
        else:
            assert delta < 0.0 and abs(delta) < 2 * sd
    for win in [(-230, 500), (500, 1400)]:
        m = ground.fit(ground.restore(d, 6), win)
        print("V", win, m["count"], m["amp"], m["sd"])
    for name in ["15664", "15785", "ogle-I_o4", "ogle-V_o4"]:
        t, m, _ = d[name].T
        t = t - 2457000 if t[0] > 1e6 else t - 7000
        if name.startswith("ogle"):
            use = (phase(t) < -0.05) | (phase(t) > 0.2)
            t, m = t[use], m[use]
        r, amp = gaia.power(
            t,
            10 ** (-0.4 * (m - np.median(m))),
            np.array([1.099566, 1.26622, 0.76174, ground.F25, F, 14.01223]),
        )
        print("OGLE", name, len(t), r.round(4), amp.round(2))
        if name == "15664":
            assert r[0] > 0.18
        if name == "15785":
            assert r[1] > 0.53


def overlap(d):
    # Deliberately worsen the cadence of TESS to match Sky Patrol timestamps.
    # Apply only the camera-level terms from the complete fit, retaining orbital structure.
    survey = ground.restore(d, 0)
    for a in waves.byyear(d["hours"]):
        start, stop = a[:, 0].min(), a[:, 0].max()
        x = [ground.fit(ground.restore(d, i), (start, stop)) for i in [0, 5]]
        z = waves.profile(a)
        q = 2 * len(np.unique(z["cycle"]))
        b = np.linalg.lstsq(z["X"], z["y"], rcond=1e-8)[0]
        corrected = (z["y"] - z["X"][:, :q] @ b[:q]) / z["w"]
        t = z["t"]
        times = survey.t.to_numpy()
        j = np.searchsorted(t, times).clip(1, len(t) - 1)
        ix = j - (abs(t[j - 1] - times) <= abs(t[j] - times))
        k = abs(times - t[ix]) < 0.045
        sub = survey[k].copy()
        sub["flux"] = corrected[ix[k]]
        sim = ground.fit(sub, (t.min() - 0.1, t.max() + 0.1))
        print(
            "simultaneous season",
            round(start),
            "default/sub (amp, se)",
            np.round([[r["amp"], r["sd"]] for r in x], 4).ravel(),
            "sparse TESS (n, amp, scale, design condition)",
            sim["count"],
            np.round([sim["amp"], sim["sd"], np.linalg.cond(sim["X"])], 3),
        )
        if 2900 < start < 3000:
            close(
                [sim["count"], sim["amp"], x[0]["amp"], x[1]["amp"]],
                [28, 3.256, 0.2182, 0.1010],
                0.001,
            )


def sensitivity(d):
    m = ground.restore(d, 0)
    for i, w in enumerate(
        [ground.WINDOWS[0], ground.WINDOWS[-1], (3500, m.t.max() + 1)]
    ):
        g = ground.fit(m, w)
        u, s = waves.empirical(g)
        print(
            "comparison frequencies",
            len(s),
            int(sum(s >= g["amp"])),
            g["amp"],
            np.percentile(s, 95),
        )
    for s in [ground.F25, 25 / PER, 0.76174, 0.76246]:
        print(
            s,
            "ground amplitudes",
            np.round([ground.fit(m, w, freq=s)["amp"] for w in ground.WINDOWS], 4),
        )
    # A color-based flux is a sensitivity check, not a correction to detector counts.
    c = 0.278987
    T = 13.438624 - 0.00522555 * c**3 + 0.0891337 * c**2 - 0.633923 * c + 0.0324473
    print("approximate color transform T, e-/s", T, 10 ** ((20.44 - T) / 2.5))


def context(d):
    from spatial import ARC, project_maps

    x = d["hours"]
    # Retrospective. Does the optical reference vanish with the small wave?
    # The eclipsers use the same cameras, but separate light.
    for j, (S, a) in enumerate(zip(waves.SEASONS, waves.byyear(x))):
        ref = anchors() / ARC
        near = [
            np.linalg.norm(project_maps(maps(d, S, k), ref, [k])[0, :, k - 4])
            for k in (4, 5)
        ]
        print("eclipse doubles at both OGLE coordinates", np.round(near, 4))
        assert 2.70 < near[1] < 2.81
        clean = a[a[:, 5] < 1.25]
        print(
            "low background hours, amplitude, S93 sector alone",
            len(clean),
            waves.profile(clean)["amp"],
            waves.strength(clean[clean[:, 3] == 93])[:, 2] if j == 3 else "-",
        )
        if j == 3:
            assert waves.profile(clean)["amp"] < 0.12
            assert waves.strength(clean[clean[:, 3] == 93])[0, 2] < 0.90
        z = waves.profile(a)
        v = waves.nearby(z)
        full = waves.nearby(waves.profile(a, mask=(0, 0), order=17))
        pos = find(maps(d, S, 9), [9])[0]
        print(
            "n24 sky arcsec",
            pos.round(2),
            "n24,25 joint amplitude + deletion scales",
            v.round(4),
            "with all phases",
            full.round(4),
        )
        close(
            v[:, 0],
            [[1.218, 2.686], [0.407, 1.454], [1.426, 0.173], [0.540, 0.224]][j],
            0.001,
        )
        if j == 2:
            assert np.linalg.norm(pos - [0.47684, 0.67159]) < 1.5
            for k in range(6):
                g = ground.fit(ground.restore(d, k), ground.WINDOWS[j])
                print(
                    "2023 proxy, n24 in Sky Patrol window",
                    k,
                    waves.nearby(g)[0].round(4),
                )
    yr = np.ptp(x[:, 0]) / 365.25
    df = 25 / PER**2 * (11.1 * yr / 86400)
    late = waves.byyear(x)[-1]
    print(
        "period hours, span yr, drift /day, rectangular coherence factor",
        24 / ground.F25,
        yr,
        df,
        np.sinc(df * np.ptp(late[:, 0])),
    )
    a = (48 * (PER / 365.25) ** 2) ** (1 / 3)
    print(
        "illustration: semimajor axis AU, closest separation in solar radii, distance ly",
        a,
        a * (1 - 0.513) * 215.032,
        49590 * 3.26156,
    )
    # Compare cuts by camera. One noisy camera is nearly flat.
    q = ground.restore(d, 0)
    for c in sorted(q.camera.unique()):
        z = [
            ground.fit(q[q.camera == c], w)
            for w in (ground.WINDOWS[0], ground.WINDOWS[-1])
        ]
        print(
            "only",
            c,
            "amplitude and uncertainty",
            np.round([[g["amp"], g["sd"]] for g in z], 4),
        )
    print("high sky, S93 maximum", np.max(x[x[:, 3] == 93, 5]))
    print(
        "observed and exact harmonic rates (cycles/day)",
        F,
        230 / PER,
        ground.F25,
        25 / PER,
    )


def field_ledger(a):
    # A complete candidate disposition can be streamed without a second catalog.
    import csv, sys

    I, best, rank = gaia.sweep(a)
    scores = dict(zip(I, rank))
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "source_id",
            "east_arcsec",
            "north_arcsec",
            "G",
            "visits",
            "half_score",
            "fast_score",
            "double_score",
            "control_field_max_ge",
            "status",
        ]
    )
    for i, sid in enumerate(a["sid"]):
        values = scores.get(i)
        if values is None:
            data = ["", "", "", "", "under 24 valid G transits"]
        else:
            data = [
                *values,
                int(sum(best[1:] >= values.max())),
                "no qualifying TESS location",
            ]
        out.writerow(
            [sid, a["east"][i], a["north"][i], a["mag"][i], a["count"][i], *data]
        )


def check_field(a):
    assert len(a["sid"]) == len(np.unique(a["sid"])) == 2919
    assert np.all(np.diff(a["sid"]) > 0)
    assert a["count"].sum() == len(a["time"]) == len(a["flux"])
    assert np.all(np.isfinite(a["flux"])) and np.all(a["flux"] > 0)
    assert np.all(np.isfinite(a["time"]))
    assert np.max(np.abs([a["east"], a["north"]])) <= 121.8
    gaia.standard(a)
    I, best, rank = gaia.sweep(a)
    count = (best[1:] >= best[0]).sum()
    print(
        "Gaia field, searched, below cut, visits, control maxima >= field",
        len(a["sid"]),
        len(I),
        len(a["sid"]) - len(I),
        a["count"].sum(),
        count,
    )
    print(
        "observed field maximum and comparison median, p95, max",
        best[0],
        np.percentile(best[1:], [50, 95, 100]),
    )
    for j in range(3):
        i = I[j]
        k = np.argmax(rank[j])
        t, y = gaia.star(a, i)
        v = np.array([F / 2, F, 14.01223])[k]
        R, amp = gaia.power(t, y, v)
        halves = [
            gaia.power(t[b], y[b], v)[0] for b in np.array_split(np.arange(len(t)), 2)
        ]
        print(
            "high rank, ID, G, east, north, n, frequency, normalized score, fraction, ppt, chron. half fractions",
            a["sid"][i],
            a["mag"][i],
            np.round([a["east"][i], a["north"][i]], 2),
            len(t),
            v,
            rank[j, k],
            R,
            amp,
            np.round(halves, 4),
        )
    print(
        "field ranks by target and both benchmarks",
        [int(np.flatnonzero(a["sid"][I] == int(k))[0]) + 1 for k in gaia.BENCH],
    )
    sep = np.hypot(a["east"] - 0.47684, a["north"] - 0.67159)
    print(
        "G of brightest neighbours within 10 and 42 arcsec",
        [np.nanmin(a["mag"][(sep > 1) & (sep < r)]) for r in (10, 42)],
    )
    assert len(best) == 141 and len(I) == 2251 and a["count"].sum() == 145269
    assert count == 34 and a["sid"][I[0]] == 4658487521184892544
    close(best[0], 9.7041)
    alt = gaia.strict(a)
    ix, test, _ = gaia.sweep(alt)
    assert len(ix) == 2225 and sum(test[1:] >= test[0]) == 31
    print(
        "Strict Gaia stars, transits, field exceedances",
        len(ix),
        alt["count"].sum(),
        sum(test[1:] >= test[0]),
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--field-ledger",
        action="store_true",
        help="emit every Gaia decision as CSV and exit",
    )
    if ap.parse_args().field_ledger:
        field_ledger(load("field.npz"))
        return
    d = load("light.npz")
    camera(d)
    telescope(d)
    ground_check(d)
    overlap(d)
    sensitivity(d)
    context(d)
    check_field(load("field.npz"))
    print("PASS | weaker 31.5 h component, no recovery of the published fast pair")


if __name__ == "__main__":
    main()
