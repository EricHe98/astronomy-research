"""Run entirely from the compact archive extract, including the failed gates."""

import argparse
import hashlib
from itertools import product
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose as close

from diagnose import edge, orbital_fit, phase_injections, surface
from frames import locations
from obtain import read
from physics import inject, predict, profile, scale
from pulse import T0, P, calibrate, combine, fit
from testclock import analyze, offsets, show

PACK = Path("photometry.npz")
SHA = "3c3bfc4bdb2946915edc476c738704908fc0f17c1c50a73c21368c4cf7f36bd3"
GROUPS = (["early"], ["reserve"], ["early", "reserve"])


def packet():
    assert hashlib.sha256(PACK.read_bytes()).hexdigest() == SHA
    with np.load(PACK, allow_pickle=False) as f:
        data = dict(f)
    assert sum(k.startswith("file_") for k in data) == 25
    return data


def upper_support(res):
    # Each sector's extremum at each possible event count is sufficient.
    choices = []
    for a in res["scores"][1:].transpose(1, 0, 2):
        choices.append([(max(a[a[:, 1] == j, 0]), j) for j in np.unique(a[:, 1])])
    return max(combine(p) for p in product(*choices))


def fixed(data):
    expected = [
        (209.98, 63.42, 63.26, 0, 72, 0),
        (171.33, 50.17, 110.35, -12, 48, 2),
        (190.33, 46.10, 60.36, 0, 72, 0),
    ]
    for keys, (amp, off, jack, center, width, n) in zip(GROUPS, expected, strict=True):
        z = read(data, keys)
        r = analyze(z)
        show(z, r)
        close([r["amp"], r["off"], r["jack"]], [amp, off, jack], atol=0.03)
        assert len(r["null"]) == 150 and max(r["null"]) < r["amp"]
        assert (r["random"] >= r["amp"]).sum() == n
        print("maximum achievable by randomized phases", upper_support(r))
        c, d, v, g, i = surface(z)
        print(
            "free offset (min), duration (min), amplitude (ppm), nominal gain",
            c[i],
            d[i],
            v[i],
            g[i],
        )
        assert (c[i], d[i]) == (center, width)
        print("contacts", len(edge(z)), edge(z)[:, 2:].mean(0))
        if keys == ["reserve"]:
            assert r["amp"] / r["noise"] < 2
    assert 3.1 < r["amp"] / r["noise"] < 4
    assert sum(r["scores"][0, :, 1]) == 59
    coverage = [sum(len(item[1]) for item in fit(c, full=True)[2]) for c in z.values()]
    assert coverage == [1489, 1583, 1616, 1611] and sum(coverage) == 6299
    close(edge(z)[:, 2:].mean(0), [200.37, 172.07], atol=0.01)
    # Is a smooth tidal double wave enough to counterfeit the local jump?
    tide = []
    for t, _, dt in z.values():
        a = 2*np.pi*(t-T0)/P
        tide.append(fit((t, -563*np.cos(a) - 3661*np.cos(2*a), dt)))
    print("local samples per sector and tidal leakage, ppm", coverage, combine(tide))
    close(combine(tide), 0.055, atol=0.001)
    missed = []
    single = []
    for i, (sector, curve) in enumerate(z.items()):
        _, records, _ = fit(curve, full=True)
        for n, c, before, inside, after, ok in records:
            print(
                "crossing",
                sector,
                n,
                round(c, 7),
                before,
                inside,
                after,
                "in" if ok else "out",
            )
            if not ok:
                missed.append(n)
            else:
                temp = r["scores"][0].copy()
                temp[i] = fit(curve, drop=[n])
                single.append(combine(temp))
    assert missed == [-442, 18, 26, 35]
    print("omit event", min(single), max(single))
    print(
        "omit sector", [combine(np.delete(r["scores"][0], i, axis=0)) for i in range(4)]
    )
    return z


def same_aspect(z):
    from diagnose import repeat_view, spin_check
    from pulse import SPIN

    wd, ns = profile(3580), profile(12)
    assert list(z) == [6, 7, 33, 34]
    for turns in (1, 2):
        a, eras, scales, base = spin_check(z, turns)
        print("same-aspect turns, sector rises and counts", turns, a)
        print("early, late and total", eras, combine(a))
        print("scatter by phase, half-sector, sector, season", scales)
        print("same points without matching, 0 / 11 harmonics", base)
        response = []
        for template in (wd, ns):
            signal = [(t, predict(t, template, T0), dt) for t, _, dt in z.values()]
            response.append(combine([
                fit(repeat_view(c, turns*SPIN), rot=0) for c in signal
            ]))
        print("WD and NS model through same extraction", response)
        expected = ([336.67, 158.01, 243.45, 50.00, 47.42, 55.62, 89.33, 242.04, 185.69]
                    if turns == 1 else
                    [228.26, 180.54, 202.35, 83.18, 64.65, 37.88, 23.86, 205.55, 201.81])
        close([*eras, combine(a), *scales, *base], expected, atol=0.02)
        close(response, [111.3, 132.95], atol=0.06)
        assert a[:, 1].sum() == (46 if turns == 1 else 35)


def physical(z):
    print("Rstar b RE projected separation", scale())
    for radius in (3580, 12):
        for rs in (1.02, 1.08, 1.14):
            q = profile(radius, rstar=rs)
            predicted = combine(
                [fit((t, predict(t, q, T0), dt)) for t, _, dt in z.values()]
            )
            print("radius/stellar radius/peak/box", radius, rs, q[1][0], predicted)
            if rs == 1.08:
                close(predicted, 107.63 if radius == 3580 else 128.03, atol=0.02)
    for seconds in [4311, 4836, 5361]:
        d = seconds / 86400
        q = profile(duration=d)
        sim = [(t, predict(t, q, T0), dt) for t, y, dt in z.values()]
        contacts = edge(dict(zip(z, sim, strict=True)))[:, 2:].mean(0)
        print("signed ingress, egress jumps at fixed contacts", contacts)
        if seconds == 4836:
            close(contacts, [52.10, 51.66], atol=0.01)
            close(combine([fit(s) for s in sim]), 70.53, atol=0.01)
        print(
            "true crossing (s), recovered with frozen and matched boxes",
            seconds,
            combine([fit(s) for s in sim]),
            combine([fit(s, d=d) for s in sim]),
        )
    for what, values in [
        ("d", np.array([4311, 4836, 5361]) / 86400),
        ("p", P + np.array([-6, -2, 0, 2, 6]) * 1e-6),
        ("t0", T0 + np.array([-10, -5, 0, 5, 10]) / 1440),
        ("t0", [T0 + P / 2]),
        ("order", [2, 4]),
        ("rot", [0, 16]),
        ("span", [2]),
    ]:
        for val in values:
            a = [fit(c, **{what: val}) for c in z.values()]
            print(what, val, np.array(a)[:, 0].round(1), combine(a))


def field(data):
    for key, kind in [(["fast"], "pdc"), (GROUPS[-1], "sap")]:
        curves = read(data, key, kind)
        print(kind, key, [fit(v) for v in curves.values()], edge(curves)[:, 2:].mean(0))
        if key == ["fast"]:
            show(curves, analyze(curves))
    for s in [33, 34, 61, 87]:
        k = f"ffi{s}_"
        print("detector", s, data[k + "detector"])
        if s == 87:
            assert data[k + "detector"][2] > 2050 and np.all(
                data[k + "field"][1:11] == 0
            )
            continue
        a = data[k + "amp"]
        u = (data[k + "t"], data[k + "flux"], data[k + "meta"][2])
        close(fit(u)[0], a[1], atol=0.005)
        print("radii", a, "edges", edge({s: u})[:, 2:].mean(0))
        if s == 61:
            assert data[k + "detector"][2] > 2048
            close(analyze({s: u})["noise"], 635.78, atol=0.1)
            print("S61 shifts", [fit(u, T0 + i / 1440)[0] for i in [-10, -5, 0, 5, 10]])
    for shrink in (0.05, 0.2):
        amp, fixed, free = locations(data, shrink)
        print("pixel templates", shrink, amp.round(1), fixed.round(2), free.round(2))
    close(fixed[[0, 1, 4]], [30.7, 0, 23.5], atol=0.1)
    close(free[[4, 0]], [50.5, 43.1], atol=0.1)


def controls(data, z):
    for key, p, d, sign, split in [
        ("planet", 0.926118, 0.0525, -1, 1),
        ("lens", 21.705295, 0.25, 1, 6),
    ]:
        curves = read(data, [key])
        a = calibrate(curves, p, d, sign, split)
        print(key, "blind phase, amplitude, off-phase scatter and count", a)
        assert abs((a[0, 0] - a[1, 0] + p / 2) % p - p / 2) < d / 2
        assert sign * a[-1, 1] / a[-1, 2] > 3
        close(a[-1, 1], -149 if key == "planet" else 235, atol=0.7)
    v = inject(curves)
    print(
        "paired shift, positive, null above 100 ppm, null scatter",
        np.median(v[:, 1] - v[:, 0]),
        sum(v[:, 1] > 0),
        sum(v[:, 0] > 100),
        np.std(v[:, 0], ddof=1),
    )
    assert (sum(v[:, 1] > 0), sum(v[:, 0] > 100)) == (250, 10)
    a = phase_injections(z)
    base, added = a[:, 0].T
    noise = np.maximum(a[:, 1], base.std(ddof=1))
    strong = ((a[:, 0] / noise) >= 4).sum(axis=0)
    print(
        "real phase shifts, positive, at least observed, >=4 scales without and with lens",
        np.percentile(added - base, [0, 50, 100]),
        sum(added > 0),
        sum(added >= 190.32668),
        strong,
    )
    assert tuple(strong) == (0, 7) and sum(added > 0) == 149
    for order in (4, 8, 15, 20, 30):
        ratio, sector = orbital_fit(z, order)
        print(
            "orbital order",
            order,
            "sectors",
            sector[:, 0],
            "front, back, control rms and max",
            ratio[0],
            ratio[1],
            ratio[2:].std(),
            max(ratio[2:]),
        )
    close(ratio[0], 1.684, atol=0.002)
    for width in [10, 15, 20, 25, 30]:
        print("edge width", width, edge(z, width)[:, 2:].mean())
    for keys in GROUPS:
        curves = read(data, keys)
        vals = [edge(curves, epoch=T0 + d)[:, 2:].mean() for d in offsets()]
        print("edge controls", keys, np.std(vals), max(vals))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument(
        "--audit",
        action="store_true",
        help="also replay both blind controls, injections and harmonic alternatives",
    )
    args = p.parse_args()
    data = packet()
    z = fixed(data)
    physical(z)
    same_aspect(z)
    field(data)
    if args.audit:
        controls(data, z)
    print(
        "PASS — 59 crossings. Neither the reserved nor the combined strength gate passed."
    )
