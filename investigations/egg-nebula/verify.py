"""Cache-free checks of the fixed estimators and explicitly retrospective sensitivity tests."""

from calibration import *
import sys


def verify(write=False):
    d = load()
    stars = pd.read_csv(ROOT / "stars.csv", dtype={"source_id": str})
    archive = pd.read_csv(ROOT / "products.csv")
    assert len(archive) == 15 and archive.sha256.str.fullmatch("[a-f0-9]{64}").all()
    assert archive["product"].nunique() == 15 and (archive.filter1 == "F606W").all()
    pairs = []
    ledgers = []
    for i, (a, b) in enumerate(KEYS):
        dt = epoch(b) - epoch(a)
        group = a + "-" + b
        s = align_test(stars[stars.pair == group])
        l = tip_speed(d["lobe" + a], dt)
        print("Gaia gate", group, s.round(4), "lobe rate", round(l, 4))
        assert s[0] >= 8 and s[2] < 25 and s[4] < 15
        np.testing.assert_allclose(
            s,
            [[8, 81.25, 8.79, 19.23, 1.76], [9, 63.01, 10.67, 34.12, 4.13]][i],
            atol=0.025,
        )
        np.testing.assert_allclose(l, [2.019, 2.10][i], atol=0.003)
        est, floor, t, p = systematics(d, i, s)
        np.testing.assert_allclose(
            est,
            [
                [5.8053, 6.0567, 0.2514, 5.9138, 0.259],
                [5.4948, 6.5586, 1.0638, 5.5438, -0.5044],
            ][i],
            atol=0.001,
        )
        np.testing.assert_allclose(
            floor,
            [
                [0.69, 1.2454, 1.5863, 0.628, 1.5895],
                [1.882, 2.089, 2.323, 1.399, 1.979],
            ][i],
            atol=0.008,
        )
        assert (p.valid & p.low.isin(MATCH)).sum() == [32, 27][i]
        assert not any(p.valid & (p.low == 16) & (p.zone == "waist"))
        assert (p[p.valid & p.low.isin(MATCH)].speed > 0).all()
        print(
            "registered pair counts by region",
            p[p.valid]
            .groupby(["low", "zone"])
            .size()
            .unstack(fill_value=0)
            .to_numpy()
            .tolist(),
        )
        for lo in [6, 8, 12, 16]:
            r = p[p.valid & (p.low == lo)]
            print(
                lo,
                len(r),
                round(r.speed.median(), 3),
                r.groupby("zone").speed.median().round(3).to_dict(),
            )
        t["pair"] = group
        t["dx_mas"] = t.speed * dt
        t["axis"] = t.pa % 180
        p["axis"] = p.pa
        t = t.merge(
            p[["low", "axis", "valid", "zone", "speed"]].rename(
                columns={"speed": "paired_rate"}
            ),
            on=["low", "axis"],
            validate="many_to_one",
        )
        ledgers.append(t)
        pairs.append((est, floor))
        print(
            "forecast comparison in mas",
            np.round(
                dt
                * np.array(
                    [est[3], floor[3], 5.9138252, 5.28, 10.53, 12 * 0.009 * 1000 / 6.65]
                ),
                2,
            ),
        )
    x, e = pairs[0]
    y, f = pairs[1]
    assert abs(x[3] - y[3]) < 2 * np.hypot(e[3], f[3])
    for z, h in pairs:
        assert z[3] > 3 * h[3] and abs(z[3] - x[3]) < min(
            abs(z[3] - 10.53), abs(z[3] - 12 * 9 / 6.65)
        )
        assert z[2] < 2 * h[2]
    print("upper waist screens", (x[2] + 2 * e[2]).round(2), (y[2] + 2 * f[2]).round(2))
    assert x[2] + 2 * e[2] < 4 < y[2] + 2 * f[2]
    for (a, b), expect in zip(
        [("02", "14"), ("16", "24"), ("02", "24"), ("14", "16")],
        [5.766, 5.551, 5.781, 6.622],
    ):
        p = opposed(table(d, a, b))
        np.testing.assert_allclose(metric(p, MATCH)[3], expect, atol=0.003)
        print(
            "shared images",
            a,
            b,
            metric(p, MATCH).round(3),
            "shift",
            round(metric(p, MATCH)[3] * (epoch(b) - epoch(a)), 2),
        )
    with np.errstate(invalid="ignore", divide="ignore"):
        for j, (a, b) in enumerate(
            [("02", "09"), ("09", "16"), ("09", "24"), ("hr", "09"), ("hr", "short")]
        ):
            p = opposed(table(d, a, b))
            v = d["bridge"][:, j, :, 1]
            for k, lo in enumerate([6, 8]):
                r = p[p.valid & (p.low == lo)]
                np.testing.assert_allclose(
                    [len(r), r.speed.median()], d["bridge"][0, j, k], atol=0.002
                )
            assert not any(p.valid & (p.low >= 12))
            print(
                a,
                b,
                "bridge 6–8 and 8–12",
                d["bridge"][0, j].round(2).tolist(),
                "one-pixel shifts",
                v.min(axis=0).round(2),
                v.max(axis=0).round(2),
            )
            if a == "hr":
                assert abs(v[0, 0] - (5.68 if b == "09" else 5.93)) < 0.01
                lag = logtest(d, a, b, 6)
                assert lag[1] == 30
                print("log-ratio comparison", lag.round(2))
    df = pd.concat(ledgers, ignore_index=True)
    dest = ROOT / "sectors.csv"
    if write:
        df.to_csv(dest, index=False, float_format="%.8g")
    pd.testing.assert_frame_equal(
        df, pd.read_csv(dest), check_dtype=False, atol=5e-4, rtol=2e-5
    )
    print("Speed at 420 pc, distance if 18 km/s, 8 and 16 arcsec times (yr)")
    for z, h in pairs:
        print(
            np.round(
                [
                    4.74047 * 0.42 * z[3],
                    18000 / (4.74047 * z[3]),
                    8000 / z[3],
                    16000 / z[3],
                ],
                1,
            )
        )
    print("PASS · outward motion repeated. The waist contrast is inconclusive.")


if __name__ == "__main__":
    verify("--write" in sys.argv)
