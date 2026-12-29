"""Offline reanalysis from roll cutouts, all Hubble comparisons and projected Webb controls."""

import csv
import sys
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose as close

from measure import END, web_response
from motion import T0, T1, TH, fieldpath, predictions
from score import PRED, center, norm, sites, trials
from stis import A, B, R, S
from webb import BANDS, POS, STEP, J, testweb


def offset(ref):
    return (np.rint(ref / S) - 39 + R) * S


def peak(d, ref=PRED):
    off = offset(ref)
    return center(d, ref - off) + off


def local(d, ref=PRED, where=None):
    p = ref if where is None else where
    return trials(d, p[None] - offset(ref))[0]


def stats(rows):
    t = rows[0, 2:6]
    f = rows[1:][rows[1:, -1] > 0][:, 2:6]
    return (
        t[0],
        max(t[1], t[3]),
        int(sum(f[:, 0] >= t[0])),
        int(sum(f[:, 1::2].max(1) >= max(t[1], t[3]))),
        len(f),
    )


def usable(m):
    return m[m[:, 2] == 1]


def repeat_error(d):
    return np.std(d, axis=0) * np.sqrt(len(d) - 1)


def astrometry(e):
    d = e["all"]
    xy = peak(d)
    jack = repeat_error([peak(np.delete(d, i, 0)) for i in range(len(d))])
    variants = np.max(
        [
            abs(peak(e[k]) - xy)
            for k in ["internal", "valid", "clipped", "small", "large", "sep"]
        ],
        axis=0,
    )
    rms = np.sqrt(np.mean(usable(e["all_compact"])[:, 6:] ** 2, axis=0))
    err = np.hypot(0.018, np.max([jack, variants, rms], axis=0))
    return xy, err, jack, variants, rms


def counts(e, key, ref):
    d = e[key]
    row = local(d, ref)[0]
    inc = usable(e[key + "_compact"])[:, 3]
    gain = np.median(inc) / 0.84

    def flux(z):
        m = local(z, ref)[0]
        return m[0] - m[2]

    jk = (
        repeat_error([flux(np.delete(d, j, 0)) for j in range(len(d))])
        if len(d) > 1
        else 0
    )
    amp = flux(d) / gain
    err = np.hypot(max(jk, row[3]) / gain, amp * np.std(inc) / np.median(inc))
    return amp, err, jk, row[3]


def future(xy, err, epoch=61244.28):
    """GO-17766 metadata midpoint. Uncertainty excludes the next observation's own noise."""
    w = (epoch - T0) / (TH - T0)
    u = (epoch - T0) / 357.7
    start = np.array([0.025, 0.021])
    return (
        A + w * (xy - A),
        np.hypot(w * err, (w - 1) * start),
        predictions(epoch)["fast"],
        np.hypot(u * np.array([0.026, 0.022]), (u - 1) * start),
        predictions(epoch)["circular"],
    )


def paired(e):
    from measure import locations

    table = e["paired"]
    values = table[:, 2:].reshape(-1, 2, 4)
    z = values[np.isfinite(values).all((1, 2))]
    close(table[0, :2], 0)
    assert np.isfinite(values[0]).all()
    for half, scores in zip(np.split(e["sep"], 2), z[0], strict=True):
        close(
            [norm(local(half, where=p)[None])[0, 0, 0] for p in locations()],
            scores,
            atol=0.0003,
        )
    print("Disjoint fixed scores (2023, forecast, circular, propagated Webb)", z[0])
    # A local-scatter score can rise even when the net count rate falls.
    first=e["sep"][:3]
    raw=np.array([local(first,where=loc)[0] for loc in locations()[:2]])
    net=raw[:,0]-raw[:,2]
    visit=[norm(local(d[None])[None])[0,0,0] for d in first]
    close(net,[.03272,.03130],atol=.00002)
    close(visit[1],-.10856,atol=.00002)
    assert net[0]>net[1] and z[0,0,0]<z[0,0,1]
    print("Weaker group old / moving count rates", net, "individual fixed scores",visit)
    # This is only a contrast in standardized scores.
    contrast = (z[:, :, 1:] - z[:, :, :1]).min(axis=1)
    changed = (contrast[1:] >= contrast[0]).sum(axis=0)
    print(
        "Minimum advantage over stationary, as high among controls, total",
        contrast[0],
        changed,
        len(z) - 1,
    )
    bright = (z[1:].min(1) >= z.min(1)[0]).sum(0)
    print("Both halves at least this bright", z.min(1)[0], bright)
    close(
        z[0],
        [[1.69477, 1.71824, 2.28820, 1.49642], [-0.22651, 2.69266, 3.40742, 2.26340]],
        atol=0.0001,
    )
    assert len(z) - 1 == 971
    np.testing.assert_array_equal(changed, [217, 88, 284])
    np.testing.assert_array_equal(bright, [348, 0, 0, 4])


def hst(e, audit):
    assert e["meta"].shape == (137, 10)
    close(e["meta"][:, 3].sum(), 12872.3046 + 625 + 3750 + 264, atol=0.01)
    close(e["profile"].sum(), 1)
    close(e["field"][:-1].std(0), [0.00412, 0.00409], atol=0.0001)
    print(
        "field minus fixed-background displacement (arcsec)",
        e["field"][-1] - e["field"][:-1].mean(0) - fieldpath(T1),
    )
    assert np.linalg.norm(peak(e["train"], A) - A) < 0.1
    blocks = [norm(local(d, A)[None])[0, 0, 0] for d in np.split(e["train"], 3)]
    close(blocks, [5.725, 7.199, 4.551], atol=0.002)
    print("2023 blocks", np.round(blocks, 3))
    for key, ref in [
        ("train", A),
        ("one", B),
        ("all", PRED),
        ("late", END),
        ("sep", PRED),
        ("valid", PRED),
        ("internal", PRED),
    ]:
        d = e[key]
        rows = e[key + "_test"]
        t = local(d, ref)
        close(norm(t[None]).ravel(), rows[0, 2:6], atol=0.0003)
        assert bool(rows[0, 6]) == bool(t[:, -1].all())
        if rows[0, 6]:
            print(key, "fixed, searched, counts >=, N", stats(rows))
        else:
            print(key, "coverage failure", t[:, 6], norm(t[None]))
        if key == "late":
            assert not all(local(np.delete(d, i, 0), ref)[0, -1] for i in range(len(d)))
            print("2026 deletion coverage failed. No flux error inferred.")
        if key in ("train", "one", "all"):
            print(
                "fixed count/s, error, jackknife and local map noise",
                np.round(counts(e, key, ref), 5),
            )
    for key, parent in [
        ("odd", "all"),
        ("even", "all"),
        ("split1", "sep"),
        ("split2", "sep"),
    ]:
        d = np.split(e[parent], 2)[int(key in ("even", "split2"))]
        rows = e[key + "_test"]
        close(norm(local(d)[None]).ravel(), rows[0, 2:6], atol=0.0003)
        print(key, peak(d).round(4), stats(rows))
    val = stats(e["all_test"])
    close(val, [3.2943, 4.3652, 1, 0, 1345], atol=0.001)
    assert not (val[0] >= 4 and val[3] / val[4] < 0.01)
    shifted = e["matched"]
    assert (
        sum(shifted[:, 0, 0] >= val[0]) == 1
        and sum(shifted[:, :, 1].max(axis=1) >= val[1]) == 0
    )
    print("shifted ranks denominator", len(shifted))
    for k, ne, npass in [
        ("train_compact", 35, 35),
        ("train_broad", 35, 21),
        ("one_compact", 36, 1),
        ("all_compact", 33, 12),
        ("all_broad", 33, 2),
        ("late_compact", 26, 0),
    ]:
        close(e[k][:, :2], sites())
        d = usable(e[k])
        assert (len(d), sum(d[:, 4] >= 4)) == (ne, npass)
        print(
            k,
            "fixed >=4 / eligible, number >80 mas off",
            npass,
            len(d),
            sum(np.linalg.norm(d[:, 6:], axis=1) > 0.08),
        )
    close(counts(e, "all", PRED)[:2], [0.8454, 0.2634], atol=0.001)
    xy, err, jk, variants, rms = astrometry(e)
    close(err, [0.046, 0.034], atol=0.001)
    close(xy, [-9.63056, 8.58963], atol=0.0001)
    print(
        "2025 position, errors, jackknife, reduction shifts, injection RMS in mas",
        np.round(1000 * np.stack([xy, err, jk, variants, rms]), 2),
    )
    check = future(xy, err)
    close(
        np.stack(check),
        [
            [-9.652, 8.678],
            [0.070, 0.052],
            [-9.623, 8.734],
            [0.089, 0.075],
            [-9.605, 8.634],
        ],
        atol=0.001,
    )
    print(
        "Future primary and fast forecasts with errors, circular rival",
        np.round(check, 4),
    )
    dt = (TH - T0) / 365.25
    amp = TH - T0
    w = amp / 357.7
    old = np.array([0.025, 0.021])
    fast = np.hypot((w - 1) * old, w * np.array([0.026, 0.022]))
    print("fast prediction sigma, combined", fast, np.hypot(fast, err))
    vel = (xy - A) / dt
    print(
        "motion and scale, mas/yr",
        1000 * vel,
        np.hypot(err, old) * 1000 / dt,
        "km/s",
        np.linalg.norm(vel) * 7.704 * 4.74047,
    )
    print(
        "separation au",
        np.linalg.norm(xy) * 7.704,
        "differential motion with own 2023",
        1000 * (xy - peak(e["train"], A)) / dt,
    )
    from stis import mat

    project = mat(66.2)
    project[1] /= -np.cos(np.deg2rad(66))
    v = vel * 7.704 * 4.74047
    sigv = np.hypot(err, old) * 7.704 * 4.74047 / dt
    radius = project @ A * 7.704
    radial = radius @ project / np.linalg.norm(radius)
    print(
        "sky speed and error, belt radial speed and error in km/s",
        np.linalg.norm(v),
        np.linalg.norm(v * sigv) / np.linalg.norm(v),
        radial @ v,
        np.linalg.norm(radial * sigv),
    )
    close(radial @ v, 1.127, atol=0.002)
    z = norm(e["rivals"])[:, 0, 0]
    close(z, [3.31, 3.97, -0.96, 1.14, 1.15, -0.46], atol=0.01)
    print("track tests", dict(zip(predictions(TH), np.round(z, 2))))
    order = [37, 39, 41, 38, 40, 42]
    per = np.array([norm(local(q[None])[None])[0, 0, 0] for q in e["all"]])
    print("fixed per visit", order, per)
    assert (per > 0).all()
    assert (
        set(e["flags"][e["flags"][:, 3] > 0, 0]) == {38} and not e["flags"][:, -1].any()
    )
    if audit:
        for name in ["small", "large", "clipped", "internal", "sep", "valid"]:
            print(name, peak(e[name]), norm(local(e[name])[None])[0, 0, 0])
        for name in ["sep", "all"]:
            a, b = np.split(e[name], 2)
            print(
                name,
                "confirmation at first peak",
                norm(local(b, PRED, peak(a))[None])[0, 0, 0],
            )
        for v in range(6):
            d = np.delete(e["all"], v, axis=0)
            print("drop", order[v], peak(d), norm(local(d)[None])[0, 0, 0])


def infrared(e, audit):
    for b in BANDS:
        t = e[b + "roll"]
        assert t[:, -1].all()
        close(web_response(b, e[b + "_reg"]), e[b + "_resp"][0], atol=1e-6)
        print(
            b,
            "fixed, max, 3x noise in microJy point, broad",
            t[0, 0],
            t[:, 1].max(),
            3 * t[0, 3] / e[b + "_resp"][:, 0],
        )
        if audit or b == "f090w":
            loc = POS - STEP * (np.rint(POS / STEP) - 51 + J)
            for k, st in zip(["high", "roll"], e[b + "_stamps"]):
                row, _ = testweb(st, loc)
                close(row[:, :4], e[b + k][:, :4], atol=0.0005)
                if b == "f090w":
                    r = e[b + k + "_controls"]
                    close(
                        [
                            len(r),
                            (r[:, 0, 0] >= row[0, 0]).sum(),
                            (r[:, :, 1].max(1) >= row[:, 1].max()).sum(),
                        ],
                        e[b + k + "_ranks"],
                    )
                print(
                    k,
                    "fixed, max, N, fixed >=, searched >=",
                    row[0, 0],
                    row[:, 1].max(),
                    e[b + k + "_ranks"],
                )
    close(e["f090wroll"][0, 0], 1.23, atol=0.003)
    close(e["f090wroll_ranks"], [973, 132, 603])
    assert e["f090wroll"][:, 1].max() < 3


if __name__ == "__main__":
    audit = "--audit" in sys.argv
    with Path("inputs.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len({(r["product"], r["range"]) for r in rows}) == 175
    assert len({r["product"] for r in rows}) == 159
    assert all(len(r["sha256"]) == 64 for r in rows)
    e = np.load("evidence.npz", allow_pickle=False)
    hst(e, audit)
    paired(e)
    infrared(e, audit)
    from nircam.recheck import read, replay
    replay(*read())
    print(
        "PASS · suggestive follow-up position only. Both strong-detection gates failed."
    )
