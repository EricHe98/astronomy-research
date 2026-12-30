"""Offline replay. Data paths resolve beside the script."""

import json, hashlib
from pathlib import Path
import numpy as np
from measure import PA, coords, instruments, local, moments, net, single, cut, grid
from calibrate import trial, calibration
from polar import polar, fluxes
from spread import equal, cross, simulate, transfer, blur_scene
from detector import cleaned
from field import field_check
from apertures import acceptance

ROOT = Path(__file__).resolve().parent


def read():
    assert (
        hashlib.sha256((ROOT / "jet.npz").read_bytes()).hexdigest()
        == "55b4d69c5adcb172ee2455af490775fc21e8bcb3bb93b32b364be4af812362e9"
    )
    with np.load(ROOT / "jet.npz", allow_pickle=False) as f:
        a = dict(f)
    manifest = json.loads(a["manifest"].tobytes())
    raw = {}
    data = {}
    for k, (uri, c, m, h) in [
        (k, row) for k, row in manifest.items() if k != "control"
    ]:
        if c is None:
            raw[k] = (a[k].astype(float), a["dq" + k].astype(int), np.array(m), h)
        elif k in ("18u", "18b", "18i"):
            assert np.nanmax(a[k]) < 0.01 * np.nanmax(a["19" + k[2]])
        else:
            assert np.isfinite(a[k]).all() and np.ptp(a[k]) > 0
            data[k] = (a[k].astype(float), np.array(c), np.array(m), h)
    assert len(data) == 29 and len(raw) == 58
    return a, data, raw, instruments(data)


def wings(s):
    return [(a, local(a, p, mat, method="wings")[0], mat, r) for a, p, mat, r in s]


def variants(s):
    a = net(s)
    w = wings(s)
    f = np.r_[
        a[::-1],
        [net(s, dx=dx)[1] for dx in (-0.02, 0.02)],
        [net(s, r=r)[1] for r in (0.14, 0.185)],
        [net(s, dy=dy)[1] for dy in (0.18, 0.24)],
        net(w)[1],
    ]
    pro = np.array(
        [
            moments(s),
            moments(s, half=0.08),
            moments(s, half=0.12),
            moments(s, dx=-0.025),
            moments(s, dx=0.025),
            moments(s, mode="raw"),
            moments(w),
        ]
    )
    ctrl = np.array([net(s, PA + np.deg2rad(a))[1] for a in range(60, 121, 15)])
    return f, pro[:, 1], pro[:, 2], ctrl


def compare(t, v, o=None):
    r = []
    for j, (a, b) in enumerate(zip(t[:3], v[:3])):
        change = b - a
        floors = [(0.05 * a[0], 5.0, 3.0)[j], max(abs(change - change[0]))]
        if j == 0:
            floors.append(max(abs(t[3] - v[3])))
        if o is not None:
            floors.append(abs(a[0] - o[j][0]))
        r.append((change[0], max(floors), change[0] / max(floors)))
    return np.array(r)


def stats(a, data, d):
    for k, s in d.items():
        r = trial(s, PA)
        print(
            "two centers, gap, residual gain, one center, moment, width, aperture (shape only for polarizers, WFPC2 and F444W)",
            k,
            r.round(2),
        )
        if k == "14v":
            np.testing.assert_allclose(r[:2], [381.1, 464.9], atol=0.11)
            assert max(abs(r[:2] - [359, 478])) > 20
    m = {
        k: variants(s)
        for k, s in d.items()
        if k[:2] in ("14", "15", "16", "18", "19", "25", "26")
    }
    for k, s in m.items():
        print(
            k,
            "net/opposite, center, width, Gaussian",
            np.r_[s[0][:2], s[1][0], s[2][0], single(d[k])[0]].round(3),
        )
    for k, z in a.items():
        if not k.startswith("w"):
            continue
        name = k[1:]
        t = d[name[:3]]
        im, p, mat, _ = t[["0", "60", "120"].index(name[3:]) if name[2] == "p" else 0]
        y, x = np.indices(z.shape)
        X, Y = (
            coords(PA).T
            @ mat
            @ (
                np.array([x, y]).reshape(2, -1)
                - (p + len(z) // 2 - len(im) // 2)[:, None]
            )
        ).reshape(2, *z.shape)
        assert np.all(z[np.hypot(abs(X) - 0.42, Y) <= 0.165] > 0)
    return m


def exposures(raw):
    native = {}
    for mask in [~(32 | 64 | 128), -1]:
        for band in ["02p", "16p", "18p", "26p"]:
            rows = []
            for i in ["0", "1"]:
                values = [raw[band + b + "_" + i] for b in ["0", "60", "120"]]
                s = [cleaned(v, mask=mask) for v in values]
                roll = np.mean([v[-1]["roll"] for v in values])
                rows.append(
                    [
                        100 * abs(polar(fluxes(s, x, r), roll, band == "02p"))
                        for x, r in ((0.42, 0.1625), (0.52, 0.09))
                    ]
                )
            native[band, mask] = np.array(rows)
            print(
                "split FLTs, full/downstream %", band, mask, np.round(np.ravel(rows), 2)
            )
        assert (
            min(native[b, mask][:, 1].min() for b in ["16p", "18p"])
            - native["26p", mask][:, 1].max()
            > 6
        )
    direct = {}
    for band in ["19u", "19b", "19i", "14v", "26u", "26b", "26i", "26v"]:
        counts = []
        for k, v in raw.items():
            if not k.startswith(band):
                continue
            x = net([cleaned(v, wings=band == "14v")])[1] * v[-1]["cal"]
            if v[-1]["flag"] != "NORMAL":
                print("excluded", k, v[-1]["flag"], round(x, 2))
                continue
            counts.append(x)
        direct[band] = np.array(counts)
        print("detector frames, approximate microJy", band, direct[band].round(2))
    return direct


def intensity(a, d, m, direct):
    q = {}
    eff = {}
    for band in "ubiv":
        pre = "14v" if band == "v" else "19" + band
        post = "26" + band
        change = compare(m[pre], m[post], m.get("15" + band))
        print("frozen change / scale / ratio", band, change.round(3).ravel())
        assert np.all(abs(change[:, 2]) < 3)
        f0 = m[pre][0][0]
        f1 = m[post][0][0]
        control = a["comp" + band]
        good = control[control[:, 2] >= 0.5]
        rat = good[:, 4:] / good[:, 2:4]
        transfer = np.median(rat, axis=0)
        mad = 1.4826 * np.median(abs(rat / transfer - 1), axis=0)
        print(
            "field",
            band,
            len(control),
            len(good),
            "median scale, scatter",
            transfer.round(4),
            mad.round(4),
        )
        # Bracket applying or ignoring aperture-specific field normalization.
        # For the single UV comparison use 10%, no empirical dispersion.
        floor = max(
            change[0, 1] / f0,
            *mad,
            0.10 if len(good) < 2 else 0.05,
            *(np.std(direct[v], ddof=1) / np.mean(direct[v]) for v in (pre, post))
        )
        largest = max(
            f1 / f0,
            f1 / f0 / transfer.min(),
            np.median(direct[post]) / np.median(direct[pre]),
        )
        limit = largest - 1 + 3 * floor
        if band in "bv":
            eff[band] = acceptance(d[post][0])
            np.testing.assert_allclose(
                min(eff[band]), 0.82169 if band == "b" else 0.81324, atol=0.0001
            )
            print(
                "min, median transfer, added-light stress limit",
                np.round(
                    [min(eff[band]), np.median(eff[band]), limit * f0 / min(eff[band])],
                    4,
                ),
            )
        print(
            "direct ratio, upper ratio, floor, growth stress (%)",
            band,
            np.round([f1 / f0, largest, floor, limit * 100], 4),
        )
        q[band] = (f1 / f0, largest, floor, limit)
    # Relative numbers from independent camera. Smooth local power law only.
    w = np.log(700.0 / 477.26) / np.log(803.42 / 477.26)
    for year in ("15", "19", "26"):
        y = np.array([m[year + b][0][0] for b in "ubi"])
        print(
            year,
            "spectral index, F070 prediction",
            np.log(y[-1] / y[0]) / np.log(803.42 / 236.52),
            y[1] ** (1 - w) * y[2] ** w,
        )
    print("Webb F070 measured", m["25r"][0][0])
    for i, j in [("18p", "26p"), ("19b", "25r"), ("19i", "25r")]:
        diff = compare(m[i], m[j], m.get("16p") if i == "18p" else None)
        if j == "25r":
            diff[1, 1] = np.hypot(diff[1, 1], 10)
        print("secondary position tests", i, j, diff[1, :2].round(2))
    return q


def polarization(a, data, d):
    keys = ("02p", "16p", "18p", "26p")
    filters = ("0", "60", "120")
    ps = a["ps"]
    rolls = []
    # Undo filter-specific count conversion (almost identical at the three angles).
    visits = []
    for k in keys:
        rolls.append(np.mean([data[k + f][3]["PA_V3"] for f in filters]))
        ss = []
        for f, (im, p, m, r) in zip(filters, d[k]):
            header = data[k + f][3]
            factor = (
                header["PHOTFLAM"] * header["PHOTPLAM"] ** 2 / 2.99792458e18 * 1.0e29
            )
            ss.append((im / factor, p, m, r))
        visits.append(ss)
    prof = []
    homog = []
    forward = []
    for j, (s, roll) in enumerate(zip(visits, rolls)):

        def measure(st, x=0.52, r=0.09, mode="local", pa=PA):
            return polar(fluxes(st, x, r, mode=mode, pa=pa), roll, j == 0)

        f = fluxes(s, 0.52, 0.09)
        p = measure(s)
        print(
            keys[j],
            "full and local %, EVPA, downstream sum",
            np.round(
                [
                    abs(measure(s, 0.42, 0.1625)) * 100,
                    abs(p) * 100,
                    np.angle(p, deg=True) / 2 % 180,
                    f.sum(),
                ],
                2,
            ),
        )
        prof.append(np.array([measure(s, x) for x in np.arange(32, 69, 2) / 100]))
        print(
            "alternate background, raw w/side, wings, +40mas, max along [420,600]",
            np.round(
                np.abs(
                    [
                        measure(s, mode="opposite"),
                        measure(s, mode="raw"),
                        measure(wings(s)),
                        measure(s, 0.56),
                        max(abs(prof[-1][5:15])),
                    ]
                )
                * 100,
                2,
            ),
        )
        if j == 0:
            continue
        checks = []
        for t in range(2):
            v = ps[j - 1, :, t]
            checks.append(
                [abs(measure(equal(s, v, sigma))) for sigma in (1.2, 1.6, 2.0)]
                + [abs(measure(cross(s, v)))]
            )
        print(
            keys[j],
            "PSF-matched fractions % and within-visit cross-blur",
            np.round(np.ravel(checks) * 100, 2),
        )
        homog.append(np.array(checks))
    for i in [1, 2]:
        fakes = []
        for t in range(2):
            null = transfer(visits[i], ps[i - 1, :, t], ps[2, :, t], rolls[i], rolls[3])
            fakes.append(abs(simulate(null, rolls[3])))
        forward.append(fakes)
    late = blur_scene(visits[-1])
    true = fluxes(late, 0.52, 0.09)
    current = abs(polar(true, rolls[-1]))
    blanks = [
        fluxes(late, 0.52, 0.09, pa=PA + np.deg2rad(v)) for v in range(60, 121, 5)
    ]
    fake = []
    for i in [1, 2]:
        for t in range(2):
            change, kernels = transfer(
                visits[i], ps[i - 1, :, t], ps[2, :, t], rolls[i], rolls[3]
            )
            expected = np.array(
                [amp @ fluxes(sub, 0.52, 0.09) for amp, sub in zip(change, kernels)]
            )
            for sky in blanks:
                fake.append(
                    abs(polar(expected * true.sum() / expected.sum() + sky, rolls[-1]))
                )
    print(
        "earlier sky at late roll and PSF vs measured %",
        np.round(np.array(forward) * 100, 3),
        round(current * 100, 2),
        "with rotated residuals",
        np.round(np.percentile(fake, [0, 50, 100]) * 100, 2),
        sum(y <= current for y in fake),
        len(fake),
    )
    out = a["out"]
    pick = out.mean(axis=1)[:, 1, :].min(0).argsort()[-2:][::-1]
    pp = np.array([polar(v, q) for v, q in zip(out, a["rolls"])])[:, :, pick]
    print(
        "field",
        a["nfield"],
        len(a["xy"]),
        pick,
        "stellar 100/200/300 mas",
        np.round(abs(pp) * 100, 2),
    )
    bench, loc = field_check(a["picture"], a["offsets"], a["controlroll"])
    print(
        "Pictor A control, matches and offsets",
        len(a["matches"]),
        a["offsets"].round(2),
        loc,
        "%",
        (abs(bench) * 100).round(2),
    )
    assert min(abs(bench)) > 0.25
    assert min(abs(pp[-1, 0])) > 0.07 and max(abs(pp[-1, 1])) < 0.025
    np.testing.assert_allclose(
        np.abs(np.array(prof)[:, 10]) * 100, [19.07, 21.67, 20.42, 6.85], atol=0.02
    )
    assert min(np.ravel(forward)) > current
    np.testing.assert_allclose(
        [min(fake), max(fake), current], [0.1084, 0.1879, 0.0659], atol=0.001
    )
    np.testing.assert_allclose(
        np.asarray(homog)[:, :, 1],
        [[0.1607, 0.1494], [0.1680, 0.1687], [0.1233, 0.0919]],
        atol=0.001,
    )
    np.testing.assert_allclose(abs(bench), [0.4024, 0.3657], atol=0.001)
    return np.array(prof), np.array(homog), np.array(forward), current, pp


def physical(q):
    # A hypothetical *extra* pair with 2014 B+C flux. Also test wholesale
    # replacement when all old knot light could have been inside the aperture.
    for b, wl, eff, f in [("b", 477.26, 0.821, 22.06), ("v", 592.19, 0.813, 25.48)]:
        # Worst slope in the stated range for this filter.
        old = 10.8 * (wl / 592.19) ** 1.1
        print(
            b,
            "extra 2014 pair, doubling with redistribution, 10% floor vs adopted",
            np.round(
                [eff * old / f, (2 * eff - 1) * old / f, q[b][1] - 1 + 0.30, q[b][-1]],
                4,
            ),
        )
        assert eff * old / f > q[b][-1]
        if b == "v":
            assert (2 * eff - 1) * old / f > q[b][-1]
        delta = q[b][-1] * f / eff
        print(
            "equivalent added microJy and isotropic nuLnu",
            round(delta, 3),
            4 * np.pi * (91 * 3.085678e24) ** 2 * delta * 1e-29 * 2.99792458e17 / wl,
        )


if __name__ == "__main__":
    import sys

    a, data, raw, d = read()
    m = stats(a, data, d)
    direct = exposures(raw)
    q = intensity(a, d, m, direct)
    np.testing.assert_allclose(
        [q[k][0] for k in "ubiv"], [0.9794, 0.9846, 0.9601, 0.9118], atol=0.0002
    )
    np.testing.assert_allclose(
        [q[k][3] for k in "ubiv"], [0.2794, 0.1658, 0.4262, 0.1742], atol=0.0004
    )
    np.testing.assert_allclose(
        [m[k][0][0] for k in ["14v", "19b", "25r", "26b"]],
        [25.48, 22.06, 28.09, 21.72],
        atol=0.01,
    )
    physical(q)
    polarization(a, data, d)
    if "--calibrate" in sys.argv:
        sim = calibration(d)
        for k, counts in [("fixed", [0, 38]), ("moving", [87, 56])]:
            delta = sim[k][:, 1] - sim[k][:, 0]
            np.testing.assert_allclose(
                [sum(delta[:, 2] <= -30), sum(delta[:, 4] >= 20)], counts, atol=1
            )
    print(
        "PASS: 32 target products, 58 detector frames, two PSF probes and independent efficiency control"
    )
