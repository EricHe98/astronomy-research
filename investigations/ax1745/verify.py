"""Offline checks. No FITS files, live services or archive clients required."""

import argparse, hashlib, json
import numpy as np
import pandas as pd
from clocks import ROOT, DAY, T0, pred, frames, history, validation, measure, accept
from models import (
    sample,
    shift,
    limb,
    local,
    effect,
    compare,
    binned,
    merged_fit,
    predict_new,
    rivals,
    physical,
    endpoints,
    audit_epochs,
)
from tests import diagnostics, image_check, control

STEMS = ["discovery", "chandra", "later", "mos", "nustar", "past", "pastnu"]


def near(a, b, atol=0.01):
    np.testing.assert_allclose(a, b, rtol=0, atol=atol)


def inventory():
    with (ROOT / "products.json").open(encoding="utf8") as f:
        meta = json.load(f)
    d = pd.read_csv(ROOT / "roster.csv", dtype={"obsid": str})
    assert d.obsid.nunique() == len(d) == 67 and len(meta["gti_sha256"]) == 88
    assert all(
        r["nearest_arcsec"] > 9 for r in meta["chandra"] if int(r["obsid"]) >= 28229
    )
    for stem in ["chandra", "later", "discovery"]:
        assert set(d.obsid[d.cohort == stem]) == {r["obsid"] for r in meta[stem]}
    assert len(history()) == 30
    intervals = pd.read_csv(ROOT / "intervals.csv")
    assert len(intervals) == 120 and intervals.obsid.nunique() == 36
    for stem in ["calibration"] + STEMS:
        for r, a in frames(stem):
            if a is None:
                assert r["counts"] == 0
                continue
            assert 0 <= a[0].min() <= a[0].max() <= 1
            assert np.all(a[[2, 3, 5]] <= a[1])
            assert a[1].sum() == r.get("on", r["counts"])
            if len(a) == 8:
                np.testing.assert_array_equal(a[6] + a[7], a[1])
    for name, digest in [
        (
            "counts.npz",
            "28fa6d659d5c3e7ab8d9be5763f7505e76937e18f84eabad1986dceac25382f3",
        ),
        (
            "images.npz",
            "3c1671777d18c104f8bf7ef79316ed0b03a088f6df14e0421fb671cbe6b42fc4",
        ),
    ]:
        assert hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest, name


def benchmark():
    a, b, c = validation()
    assert len(a) == 5 and all(q[3] for q in a)
    err = [row[2] for row in a]
    near(err, [-1.744, 0.104, -0.912, -0.768, 3.592])
    assert len(b) == 91 and not b.pass_gate.any() and b.score.max() > 250
    n = c.groupby("factor").good.sum().to_list()
    assert n == [635, 1026, 1062] and len(c) == 3276
    print(
        "Five pn errors in seconds", np.round(err, 3), "null", b.pass_gate.sum(), len(b)
    )
    print(c.groupby(["factor", "rise"]).good.agg(["size", "sum"]))
    print(c.groupby(["factor", "obsid"]).good.mean())
    # A gap hiding an edge cannot be filled by a superficially large rise.
    z = np.ones((2, 1300))
    z[1, 650:] = 10
    assert accept(measure(z))
    z[0, 260:1040] = 0
    z[1, 260:1040] = 0
    assert not accept(measure(z))


def table(write=False):
    tabs = []
    for stem in STEMS:
        d = diagnostics(stem)
        d.insert(0, "cohort", stem)
        tabs.append(d)
    df = pd.concat(tabs, ignore_index=True)
    df["pred_bmjd"] = T0 + pred(df.cycle) / DAY
    df["duration"] = np.where(
        df.accepted & df.ing_ok, 1419 + df.lag - df.ingress, np.nan
    )
    content = df.to_csv(index=False, float_format="%.8f", lineterminator="\n")
    p = ROOT / "contacts.csv"
    if write:
        p.write_text(content, "utf8", newline="\n")
    from io import StringIO

    def read(f):
        return pd.read_csv(f, dtype={"obsid": str})

    pd.testing.assert_frame_equal(
        read(p), read(StringIO(content)), rtol=1e-9, atol=1.0e-6
    )
    print(df.groupby("cohort").accepted.agg(["size", "sum"]))
    return df


def main(write=False):
    inventory()
    benchmark()
    log = table(write)
    pn = sample(["discovery", "later"])
    nu = sample(["nustar"])
    both = sample(["discovery", "later", "nustar"])
    past = sample(["past", "pastnu"])
    assert (len(pn), len(nu), len(both), both.obsid.nunique(), len(past)) == (
        10,
        21,
        31,
        24,
        7,
    )
    assert log.loc[log.cohort == "chandra", "accepted"].sum() == 0
    assert set(log.loc[(log.cohort == "nustar") & ~log.accepted, "cycle"]) == {
        8429,
        8449,
        8744,
        9764,
    }
    near(shift(pn), [-9.251, 68.106, 77.357])
    near(shift(nu), [-11.946, 55.102, 67.048])
    a, b = endpoints(nu)
    assert a.obsid.nunique() == 2 and b.obsid.nunique() == 4
    assert (
        abs(a.lag.median() + 10) < 30
        and abs(b.lag.median() - 65) < 30
        and shift(nu)[2] > 30
    )
    assert len(limb(both)) == 21 and (abs(both.lag) > 30).sum() == 17
    near(shift(limb(both))[2], 74.351)
    for nm, d in [("XMM", pn), ("NuSTAR", nu), ("Combined", both)]:
        print(nm, "early / late / difference", np.round(shift(d), 2))
        print(
            "local clock, error, excess ms, fit cost, published cost", local(d).tolist()
        )
        x = audit_epochs(d)
        print(
            x.groupby("season").agg(
                {"cycle": "size", "lag": "median", "duration": "median"}
            )
        )
        for k in [15, 30]:
            print("season floor", k, compare(d, k).round(2))
        effect(d)
    near(local(both)[:2], [30063.657282, 0.006998], 1.0e-5)
    for f in [15, 30]:
        for halves in [True, False]:
            print("Binned", f, halves, local(binned(both, halves), f).tolist())
        for omit in [False, True]:
            print(
                "Historical + bridge + modern quadratic, skip ASCA",
                omit,
                "floor",
                f,
                merged_fit(pd.concat([past, both]), f, omit),
            )
    near(merged_fit(pd.concat([past, both]))[:2] * 1.0e11, [-3.131, 0.359])
    near(merged_fit(pd.concat([past, both]), xmm=True)[:2] * 1.0e11, [-0.770, 0.956])
    near(local(binned(both))[:2], [30063.65752, 0.011964], 1e-5)
    near(compare(both).difference.iloc[0], -0.49)
    near(compare(both, 30).difference.iloc[0], -4.92)
    print("Fitted gap changes", rivals(both))
    for d in [nu, past]:
        err = predict_new(pn, d)
        print(
            "XMM-only modern clock error (s)",
            np.round(err, 2),
            "rms",
            np.sqrt(np.mean(err**2)),
        )
        if d is past:
            assert np.all(abs(err) > 120) and np.all(abs(d.lag) < 60)
        else:
            near(np.sqrt(np.mean(err**2)), 10.89)
    for name, k in [("discovery", 87), ("later", 90), ("nustar", 261)]:
        q = control(name)
        assert len(q) == k and not q.hit.any()
        print(
            name,
            len(q),
            "off-eclipse windows, no passes, max score",
            round(q.score.max(), 1),
        )
    used = log[log.accepted & log.cohort.isin(["discovery", "later", "nustar"])]
    assert used.bg.sum() == 11 and used.hard_ok.all() and used.core_ok.all()
    assert (used.hard - used.lag).abs().max() <= 6.01
    # Retrospective test. Changing only the eclipse width moves its two
    # edges in opposite directions. Retain only complete, accepted pairs.
    pairs = both.loc[both.ing_ok].copy()
    pairs["lag"] = 0.5 * (pairs.lag + pairs.ingress)
    near(shift(pairs)[2], 70.101)
    print("Midpoint shift (s), both limbs required", len(pairs), shift(pairs)[2])
    for inst, data in [("PN", pn), ("NuSTAR", nu)]:
        earlier, later = endpoints(data)
        # Give multiple contacts per observation only one vote.
        by_id = [v.groupby("obsid").lag.median().median() for v in [earlier, later]]
        print(inst, "one vote per observation", by_id, "change (s)", np.diff(by_id)[0])
        near(by_id, [-9.25, 62.65] if inst == "PN" else [-11.95, 54.56])
        assert max(earlier.sigma.max(), later.sigma.max()) == 5
    for jitter in (15, 30):
        print(
            "Endpoint difference sensitivity scale (s)",
            np.hypot(5, jitter) * np.sqrt(2),
        )
    epochs = audit_epochs(used)
    colors = epochs.groupby(["season", "inst"])[
        ["step_rate", "hard_fraction", "lag"]
    ].median()
    print("Spectrum of the change in count rate. Compare only within camera.")
    print(colors.round(3))
    near(colors.loc[(20251, "PN")], [6.132, 0.608, 40.913])
    near(colors.loc[(20241, "PN")], [5.350, 0.620, -9.251])
    out = used.loc[used.inst == "PN"]
    assert not out.loc[out.cohort == "later", "annulus_ok"].any()
    near(np.sqrt(np.mean(nu.lag**2)), 38.7743)
    ns = used[used.cohort == "nustar"]
    assert ns.a_ok.all() and ns.b_ok.all()
    for channel in ["core", "hard", "ramp", "a", "b", "ingress"]:
        for name, g in used.groupby("inst"):
            if g[channel].notna().any():
                if channel == "ingress":
                    g = g[g.ing_ok]
                print(
                    name,
                    channel,
                    "endpoint medians",
                    [round(v[channel].median(), 2) for v in endpoints(g)],
                )
    _, _, m = image_check()
    radius = np.hypot(m.west, m.north)
    near(radius.max(), 8.257)
    print(
        "NuSTAR maximum offset",
        radius.max(),
        "stacked rate changes",
        m[["central", "wings", "maxi"]].mean().to_dict(),
    )
    near(m.central.mean(), 2.56)
    print("Orbital scale, speed, 70s path, GR prediction", physical(70))
    print(
        "PASS: XMM and NuSTAR reproduce a drift of about a minute. Continued orbital decay is unresolved."
    )


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--write", action="store_true", help="regenerate contacts.csv")
    main(arg.parse_args().write)
