"""Cache-free replay, starting with measured fluxes. Run from any directory."""

from calibration import *
from hashlib import sha256
import argparse


def identity():
    for file, digest in {
        "measurements.npz": "8e353f69d2d8faa92b81d759e65e2d5ea872b6e2e4cd7e86b18cdf9b3fda115b",
        "frames.csv": "56df9d7cdd9b535d2523817c6923272118d3f4ca809676c0315dbab8df28dce9",
        "independent.csv": "0d28ee9d0347215f635e33f4fd25c0b20f57d86b072f556c8cec26719512f3af",
        "forecast1.csv": "2360fd96370160cf8144f3cc0ab8e5e5d84ba59647521c3804e13f3827230405",
        "forecast2.csv": "12c46ee9234a6472ac86e254e05268286e8403a9e318782692d2dc789334aac5",
        "extra.csv": "62e1714cac01155aa3540f2bea06dcdfba9e13a7f15c3500a0f2033bba5b3074",
    }.items():
        data = (ROOT / file).read_bytes()
        if file.endswith(".csv"):
            data = data.replace(b"\r\n", b"\n")
        assert sha256(data).hexdigest() == digest, file
    ids = IDS + LATE + LAST
    rows = list_of(ids) + list_of([10786, 1658])
    assert (
        len({r["root"] for r in rows})
        == len(rows)
        == len(measurements("source_sha256"))
        == 1085
    )
    assert sum(len(measurements(f"recover{i}")) for i in ids) == 41916
    z = np.vstack([measurements(f"stats{i}") for i in ids])
    assert len(z) == 947
    print(
        "Charon error, px (p50, p90, p99)",
        np.percentile(np.hypot(*z[:, 23:25].T), [50, 90, 99]),
    )
    print(
        "PID, frames, groups, then frames usable / groups before and after agreement cut per moon"
    )
    for pid in ids:
        z = measurements(f"stats{pid}")
        assert len(z) == len(list_of([pid]))
        print(
            pid,
            len(z),
            len(np.unique(z[:, 16])),
            *[
                (
                    int(valid(z, 25 + 12 * m).sum()),
                    len(stats(pid, m)),
                    len(combine(m, ids=[pid])),
                )
                for m in (0, 1)
            ],
        )


def forecasts(m, which, refit):
    d = combine(m, ids=IDS if which == 1 else IDS + LATE)
    plans = read(which, m)
    sign = harmonic(m, d)
    print("training, moon, costs and periods", which, m, sign[:3, :2])
    for i in range(3):
        np.testing.assert_allclose(
            sign[i], plans["sine" + str(i)][0], rtol=0, atol=0.0002
        )
    if refit:
        a = candidates(m, d)
        for name in ["wobble0", "fixed0"]:
            print("repeated search", name, a[name])
            assert abs(a[name][0] - plans[name][0][0]) < 0.15
    test = np.concatenate([future(pid) for pid in (LATE if which == 1 else LAST)])
    for name, (p, table) in plans.items():
        train = forecast(m, d, name, p)
        assert abs(fitloss(d[:, 1], train, np.maximum(d[:, 5], 0.05)) - p[0]) < 0.0001
        np.testing.assert_allclose(
            forecast(m, test, name, p), list(table.values()), atol=1.0e-6, rtol=0
        )
    if which == 2:
        with (ROOT / "extra.csv").open() as f:
            rows = list(csv.DictReader(f))
        for pid in [10786, 1658]:
            d = future(pid)
            group = [
                r for r in rows if int(r["proposal"]) == pid and int(r["moon"]) == m
            ]
            np.testing.assert_allclose(
                [float(r["emission_mjd"]) for r in group], d[:, 0], rtol=0, atol=1.0e-7
            )
            for name in ["sine0", "sine1", "sine2", "fixed0", "wobble0"]:
                np.testing.assert_allclose(
                    forecast(m, d, name, plans[name][0]),
                    [float(r[name]) for r in group],
                    atol=1.0e-6,
                    rtol=0,
                )


def replay(refit):
    identity()
    saved = list(csv.reader((ROOT / "visits.csv").read_text().splitlines()))
    rows = list(csv.reader(ledger().splitlines()))
    for i, (a, b) in enumerate(zip(saved, rows, strict=True)):
        assert a[:6] == b[:6] and len(a) == len(b) == 15
        for x, y in zip(a[6:], b[6:]):
            if i == 0 or not x:
                assert x == y
            else:
                assert abs(float(x) - float(y)) < 2.0e-6
    for m in [0, 1]:
        print(["Nix", "Hydra"][m], flush=True)
        d = stats(13667, m)
        P, n, recover = randoms(d[:, 0], d[:, 1], d[:, 2], d[:, 5], REF[m])
        assert abs(P - [2.000634, 0.429533][m]) < 0.00001 and n == [857, 115][m]
        assert recover == [[2, 36, 201, 254], [6, 56, 248, 256]][m]
        for which in [1, 2]:
            forecasts(m, which, refit)
        train = combine(m, ids=IDS + LATE)
        for u in [combine(m), train]:
            z = deep(m, u)
            assert abs(z[0] - [1.8262, 0.429566][m]) < 0.0001
        for col in (4, 5, 6):
            u = combine(m, col=col if col != 6 else 4, ids=IDS + LATE)
            if col == 6:
                u[:, 1] += u[:, 15]
                print(
                    "wide training-only seasonal modes",
                    harmonic(m, u[np.isin(u[:, 14], IDS)], True)[:2, :2],
                )
            print("season-intercept clock", col, harmonic(m, u, True)[:3, :2])
        bounds(m, train)
        seasonal(m, train, read(1, m)["sine0"][0])
        d = combine(m, ids=LATE)
        got = compare(1, m, d, detail=True)
        print("time-corrected holdout", len(d), int(d[:, 6].sum()))
        np.testing.assert_allclose(
            [got[name][2] for name in ["sine0", "fixed0", "wobble0"]],
            [[34.282, 39.099, 176.123], [14.611, 16.463, 19.320]][m],
            rtol=0,
            atol=0.002,
        )
        np.testing.assert_allclose(
            got["sine0"][[5, 6, 7, 8]],
            [[0.966, 31.510, 29.379, 1], [0.730, 9.887, 4.554, 4]][m],
            atol=0.002,
            rtol=0,
        )
        assert got["wobble0"][2] > got["fixed0"][2]
        sensitivity(m, d)
        cuts(m)
        webbrank(m)
        assert abs(flat(m) - [76.578, 24.325][m]) < 0.002
        assert abs(rotate(m) - [5247, 2442][m] / 262144) < 0.00001
        a = implant_scores(m)
        assert len(a) == [21, 23][m] and (a[:, 2, None] > a[:, 3:]).all()
        assert exclusions(m) == [[10, 0], [860, 369]][m]
        for pid in [10786, 1658, 17835]:
            u = (
                combine(m, ids=LAST)
                if pid == 17835
                else external(pid, m, measurements(f"other{pid}"))
            )
            for name in ("sine0", "sine1", "sine2", "fixed0", "wobble0"):
                r = result(pid, m, u, name)
                print(
                    "extra",
                    pid,
                    name,
                    "n, null, forecast, scale, power, gain, ties or better, draws",
                    r.round(4),
                )
                if pid == 1658 and m == 0 and name == "sine1":
                    assert abs(r[5] - 5.6065) < 0.002
                if name == "sine0":
                    assert (
                        abs(
                            r[5]
                            - {
                                10786: [3.549, 3.842],
                                1658: [-2.454, 2.478],
                                17835: [0.016, 1.386],
                            }[pid][m]
                        )
                        < 0.002
                    )
            if pid != 17835:
                print(
                    "aperture and centering gain",
                    [
                        round(
                            float(
                                result(
                                    pid,
                                    m,
                                    external(pid, m, measurements(f"other{pid}"), k),
                                )[5]
                            ),
                            2,
                        )
                        for k in (22, 24, 27, 31)
                    ],
                )
    print("Independent checks of phase and amplitude")
    q = both(*[combine(m, ids=LATE) for m in (0, 1)], 1)
    np.testing.assert_allclose(q[0], [15, 5.85, 11.50, 4.42, 64.75], atol=0.01, rtol=0)
    examine(1, LATE)
    if refit:
        alternate()
    print(
        "PASS · 947 WFC3 exposures, 126 WFPC2 exposures and 12 Webb mosaics. Neither precession forecast passes."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--refit",
        action="store_true",
        help="also redo the wide precession searches and reverse the adopted Hydra pole",
    )
    replay(parser.parse_args().refit)
