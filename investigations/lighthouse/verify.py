"""Socket-free replay from registered science arrays. Start in any directory."""

from hashlib import sha256
import numpy as np
from archive import PATH, read, SETS
from control import locate
from beam import fit_early, shift, centers
from tests import assess, inject
from stress import variants, rolls, fraction, survey, rotation, amplitude, timing
from mos import compare

HASH = "4924dbc85e76e0d5470c1251fd47a6c1942dd5278303c45e0d0cd100dddc44cc"


def pairs(h):
    for name, old, new in [
        ("A", h["old"][2:3], h["discovery"]),
        ("B", h["old"][3:], h["reserve"]),
    ]:
        p = fit_early(old)
        yield name, old, new, p, assess(old, new, p)


def rows(k, a, b, s):
    for j, x in enumerate(centers):
        yield [k, str(x)] + [
            f"{v:.4f}"
            for v in [
                s["dt"],
                s["d"][j],
                s["err"][j],
                np.sqrt(s["err"][j] ** 2 + 5),
                *s["pred"][1:, j],
            ]
        ]


def check(write=False):
    table = [
        [
            "pair",
            "along_arcsec",
            "baseline_yr",
            "measured_arcsec",
            "count_se",
            "working_se",
        ]
        + [f"forecast{i+1}" for i in range(16)]
    ]
    assert (
        sha256(PATH.read_bytes()).hexdigest() == HASH
    ), "Check profiles.npz against the released file"
    h = read()
    for key in ("old", "discovery", "reserve"):
        assert tuple(r["meta"][0] for r in h[key]) == SETS[key]
        for r in h[key]:
            assert (
                r["count"].shape == (330, 180, 2)
                and 0 <= r["expo"].min() <= r["expo"].max() <= 1
            )
    control = np.stack([locate(h["control"][0]), locate(np.vstack(h["control"][1:]))])
    print("MAXI north/south separations", control[:, :, 2].round(3))
    np.testing.assert_allclose(
        control[:, :, 2], [[4.58, 9.22], [6.59, 14.55]], atol=0.015
    )
    expected = {
        "A": (
            [1.015, 0.458, 1.112, -0.391, 0.311, -0.299, -0.136],
            [0.573, 164.721],
            9.9626,
            129.83,
        ),
        "B": (
            [0.386, -0.689, 0.135, 0.675, 1.032, 0.915, 0.745],
            [0.610, 182.179],
            10.80693,
            151.23,
        ),
    }
    for k, a, b, p, s in pairs(h):
        obs, cost, dt, relaxed = expected[k]
        table.extend(rows(k, a, b, s))
        years = (
            61380
            - np.average([o["meta"][1] for o in a], weights=[o["meta"][2] for o in a])
        ) / 365.25
        future = np.array([shift(z, years) for z in p])[:, 4]
        print("At 225 arcsec, MJD 61380", future.min(), future.max())
        assert 20.1 < future.min() < 20.6 and 35.9 < future.max() < 36.3
        assert s["valid"].all() and abs(s["dt"] - dt) < 0.0001
        np.testing.assert_allclose(s["d"], obs, atol=0.001)
        c = s["scores"]
        print(k, len(a), len(b), "years", s["dt"], "counts", s["n"].sum(axis=(1, 2)))
        print("shifts and counting errors", s["d"].round(3), s["err"].round(3))
        print("predicted at 225 arcsec", s["pred"][1:, 4].round(2))
        print("costs, first is stationary", c.round(2))
        print("early PA, phase, P, i, hand, delay, kpc, early cost")
        print(p.round(4))
        np.testing.assert_allclose([c[0], c[1:].min()], cost, atol=0.15)
        assert np.argmin(c[1:]) == 9 and c[1:].min() - c[0] > 9
        assert s["pred"][1:, 4].min() > 14.8 and max(abs(s["d"])) < 1.12
        sim = inject(s["n"][0], s["e"][0], p, 10.5)
        print("injection ID, stationary, turning, median error, RMS", sim.round(3))
        assert (sim[:, 1:3] == [[256, 0], [0, 256], [0, 256]]).all()
        same = rolls(b[:2] if k == "A" else b[:9], b[2:] if k == "A" else b[9:], p)
        first = rolls(h["old"][2:3], h["old"][3:], p)
        extra = rolls(h["old"][1:2], a, p)
        print(
            "same-era shifts 2014, late, and separate 2012-to-2014",
            np.stack([first, same, extra]).round(2),
        )
        assert np.max(np.abs([same, first, extra])) < 1.61
        n, theta, t = h[k]
        ids = t.sum(axis=0)
        for total in [ids, ids - t[t.max(axis=1).argmax()]]:
            print(
                "field peaks, best angle, best count, best beyond 5 deg",
                len(n),
                theta[total.argmax()],
                total.max(),
                total[abs(theta) >= 5].max(),
            )
            assert (
                abs(theta[total.argmax()]) <= 0.11
                and total[abs(theta) >= 5].max() < 0.25 * total.max()
            )
        print("intercept, tilt needed", rotation(s))
        assert abs(rotation(s)[1]) > 7.9
        for key, (d, cost, n) in variants(s, a, b, p).items():
            print(key, n, round(cost, 2), d.round(2))
            if key == "free tilt":
                assert cost < 1.2
            else:
                assert cost > 43 and n >= 6
        for floor in [2.0, 4.0]:
            slope, err = amplitude(s, floor)
            print(
                "sweep scale range, maximum scale plus two errors",
                floor,
                slope.min(),
                slope.max(),
                max(slope + 2 * err),
            )
            assert max(slope + 2 * err) < (0.19 if floor == 2 else 0.33)
        x, loss = fraction(s)
        print(
            "translated fraction, residual power",
            np.stack([x, loss.min(axis=0)]).round(4),
        )
        assert (
            loss[:, 0].min() < 0.05
            and loss[:, 10].min() > 0.25
            and loss[:, 20].min() > 0.60
        )
        smear = timing(a, b, p, s)
        print("finite season averaging", smear)
        assert smear < 0.05
        gr = survey(s, p)
        print(
            "orientation scan, early cost, first possible fold, retained, score difference",
            gr.round(2),
        )
        assert abs(gr[:, 3].min() - relaxed) < 0.25
        for key in ["mos", "alltimes"]:
            for data in [h[key], h[key][:2], h[key][2:]]:
                z, err, cov = compare(data, b)
                print(key, len(data), z.round(2), err.round(2), min(cov))
                assert min(cov) > 0.79 and max(abs(z)) < (
                    3.11 if len(data) == 4 else 5.3
                )
    import csv

    path = PATH.with_name("motion.csv")
    if write:
        with path.open("w", newline="", encoding="utf8") as f:
            csv.writer(f, lineterminator="\n").writerows(table)
    with path.open(encoding="utf8") as f:
        stored = list(csv.reader(f))
    assert stored[0] == table[0] and len(stored) == len(table)
    for r, q in zip(stored[1:], table[1:]):
        assert r[:2] == q[:2]
        np.testing.assert_allclose(
            np.array(r[2:], float), np.array(q[2:], float), atol=0.01, rtol=0.0
        )
    print(
        "Lighthouse replay passed. Both disjoint comparisons favor the persistent ridge."
    )


if __name__ == "__main__":
    import sys

    check("--write" in sys.argv)
