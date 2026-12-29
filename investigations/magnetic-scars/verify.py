import pandas as pd, numpy as np
from obtain import HERE, C, FIELD
from signal2 import clean, scan, at
from profile2 import part, best, frozen, audit
from space import check
import sys


def target(tag, ids):
    z = pd.read_csv(C / (tag + ".csv"))
    assert str(z.source_id.iloc[0]) == tag
    out = []
    for band in ["g", "bp", "rp"]:
        v = z.copy()
        for suf in ["flux", "flux_error", "obs_time"]:
            v["g_" + suf] = z[band + "_" + suf]
        t, y, e = clean(v)
        if band == "g" or tag == ids:
            out.append(pd.DataFrame(dict(id=tag, band=band, t=t, y=y, e=e)))
    return pd.concat(out)


WD = "5548080118369905408"


def trial(z):
    t, y, e = z
    n = 32
    rng = np.random.default_rng(816)
    f0 = 1 / 8.902596
    gp = np.cumsum(np.r_[True, np.diff(t) > 1])
    samples = []
    # Sign-flip at observing-group level. Detection at an externally supplied frequency.
    for amp in [0, 0.005, 0.015]:
        hits = 0
        for i in range(512):
            y0 = (y - np.median(y)) * rng.choice([-1, 1], size=gp.max() + 1)[
                gp
            ] + amp * np.cos(2 * np.pi * t * f0 + rng.uniform(-np.pi, np.pi))
            a, se = at(t, y0, e, 1 / f0)[:2]
            hits += int(a > 4 * se)
        samples.append(hits)
    return samples


def group(raw, k, band="g"):
    d = raw[(raw.id == k) & (raw.band == band)]
    return tuple(d[col].values for col in ["t", "y", "e"])


def full_flips(z):
    """Post-hoc whole-search null for J0735, preserving short visit groups."""
    t,y,e = z
    blocks = np.cumsum(np.r_[0, np.diff(t)>1])
    rng = np.random.default_rng(735)
    power = scan(*z)[1]
    return sum(scan(t, (y-np.median(y))*rng.choice([-1,1], blocks.max()+1)[blocks], e)[1] >= power for _ in range(256))


def run():
    creating = "--write" in sys.argv
    m = pd.read_csv(HERE / "stars.csv", dtype=str)
    if creating:
        raw = pd.concat(
            [target(s, WD) for s in m.id.dropna() if (C / (s + ".csv")).exists()]
        )
        raw = pd.concat([raw] + [target(i, WD).assign(band="field") for i in FIELD])
        raw.to_csv(HERE / "series.csv.gz", index=False)
    raw = pd.read_csv(HERE / "series.csv.gz", dtype={"id": str})
    if creating or "--all" in sys.argv:
        rows = []
        for i in m.id.dropna():
            z = group(raw, i)
            if not len(z[0]):
                continue
            p, power, f = scan(*z)
            p, _ = best(z, p, 1, 0.22 * p**2 / np.ptp(z[0]))
            a, se = at(*z, p)[:2]
            rows.append([i, len(z[0]), p, power, f, a, se, frozen(z, p, 1)[2]])
        d = pd.DataFrame(
            rows,
            columns=[
                "id",
                "n",
                "days",
                "power",
                "white_fap",
                "ppt",
                "se",
                "later_gain",
            ],
        )
        if creating:
            d.to_csv(HERE / "screen.csv", index=False)
        else:
            np.testing.assert_allclose(
                pd.read_csv(HERE / "screen.csv").days, d.days, rtol=2e-6
            )
    d = pd.read_csv(HERE / "screen.csv", dtype={"id": str})
    print(m.shape, len(d), d.n.sum())
    print(d.sort_values("white_fap").head(9).round(6).to_string(index=False))
    z = group(raw, WD)
    r = audit(z)
    import ground

    survey = ground.check(z, r["P"])
    ground.spectral_check(r["P"])
    field = np.array([at(*group(raw, tag, "field"),r["P"])[:2] for tag in FIELD])
    print("Neighbor maximum ppt, significance",field[:,0].max(),max(field[:,0]/field[:,1]))
    assert field[:,0].max() < .60 and max(field[:,0]/field[:,1]) < 1.8
    assert trial(group(raw, "6592315723192176896")) == [5, 471, 512]
    print(r["P"], r["early_test"], r["seasons"])
    assert abs(r["P"] - 8.902596) < 1e-5 and r["early_test"][-1] == 0
    assert (
        abs(r["prior"][0][1] - 1735.53) < 0.1 and abs(r["favored"][1][0] - 3.65) < 0.02
    )
    assert len(m) == 33 and len(d) == 31 and d.n.sum() == 2420
    assert (
        abs(r["span"] - 0.02855) < 0.0001
        and abs(r["fourier_double"][1] - 179.07) < 0.05
    )
    assert abs(r["Fe_max"] - 0.844) < 0.003
    assert all(abs(peak-r["P"]) < 0.01 for peak in r["peaks"])
    print("peaks, Fe null counts, tied, G minimum",r["peaks"],r["null"],r["tied"],r["min_phase"])
    print("Fe leave-one-out", np.round(r["omit"],3))
    np.testing.assert_allclose([r["third_gain"],r["tied"],r["double"][1][0]], [25.6,40.3,6.74], atol=.2)
    j = group(raw, "865261225234214784")
    mask = j[0] < (j[0].min()+j[0].max())/2
    np.testing.assert_allclose([scan(*part(j, m))[0] for m in (mask,~mask)],
                               [.09570930,.04057766],atol=1e-6)
    assert abs(at(*j,.300761705)[2]-.191) < .001
    if "--flips" in sys.argv:
        count = full_flips(j)
        print("J0735 group flips",count)
        assert count==45
    from signal2 import bands
    np.testing.assert_allclose(bands(*group(raw,WD,"rp"),r["P"],h=2)[0],426.19,atol=.02)
    assert r["null"] == [413,359,233]
    np.testing.assert_allclose(r["double"][1][0],6.74,atol=.01)
    assert abs(r["min_phase"]-r["Fe_max"]-.075) < .001
    print("bands", [at(*group(raw, WD, b), r["P"])[:3] for b in ["g", "bp", "rp"]])
    print("1532", at(*group(raw, "1193520666521113344"), 144.35, 59047.566)[:3])
    print("2138", d[d.id == "6592315723192176896"].days)
    for i, p in [("wd", r["P"]), ("lhs", 0.84223619)]:
        q = pd.read_csv(HERE / "sectors.csv.gz")
        q = q[q.name == i]
        np.testing.assert_allclose(
            check(q, p)[0],
            [-0.6575, 0.5263] if i == "wd" else [-0.1499, 0.1567],
            atol=0.001,
        )
        print(i, check(q, p)[:2], check(q, p, npc=0)[:2])
    if "--figure" in sys.argv:
        from chart import draw

        draw(z, r, survey)


if __name__ == "__main__":
    run()
