"""Offline numerical replay. Use --write only after the archive stages."""

from forecast import early_test, eccentric, broad, amp, swing, delta, split, basis, cov, HERE
from calibrate import BENCH, calibrate
from clocks import C, fit
import pandas as pd, numpy as np, json, sys
from scipy.optimize import brentq


def audit(x, wide=False):
    from scipy.special import ndtr
    early = x[x.site == "I"]
    x = x[x.site != "I"]
    d = x[x.site != "B"]
    b = x[x.site == "B"]
    de = d[d.site == "D"]
    a = d[d.old].copy()
    a["v"] = a.original
    a["err"] = a.sigma
    h = d[(~d.old) & (d.site == "S")]
    out = {"BOSS": swing(b), "DESI": swing(de), "later": len(h)}
    for key, s in [
        ("DR19", a),
        ("modern", d),
        ("Sloan", d[d.site == "S"]),
        ("all", x),
        ("night25", x),
        ("formal", x),
    ]:
        res = []
        for u, V, r in broad(
            s, floor={"formal": 0, "night25": 25}.get(key, 12),
            extra=0 if key == "formal" else 10, high=80 if wide else 2, n=32
        )[:5]:
            draws = np.random.default_rng(13).multivariate_normal(u, V, 10000)
            row = dict(
                P=u[0],
                K=amp(u),
                Perr=V[0, 0] ** 0.5,
                Kerr=amp(draws.T).std(),
                chi=r,
                coeff=u.tolist(),
            )
            for t, n in [(b, "B"), (de, "D")]:
                row[n] = [
                    float(delta(u, t)[0]),
                    *np.percentile(delta(draws, t), [16, 50, 84]),
                ]
            if key == "Sloan":
                # Predict the held-out BOSS swing and convolve with its measured error.
                # Cholesky fixes the basis across platforms for the Monte Carlo draw.
                draws_b = u + np.random.default_rng(731).standard_normal((200000,len(u))) @ np.linalg.cholesky(V).T
                y, err = out["BOSS"]
                z = (y - delta(draws_b, b)) / err
                row["B_tail"] = ndtr(z).mean()
                row["B_density"] = np.exp(-z*z/2).mean() / (np.sqrt(2*np.pi)*err)
            if key == "DR19":
                v = h.v.values - basis(h, u[0], False) @ u[1:]
                row["later_fixed_chi"] = v @ np.linalg.solve(cov(h), v)
            res.append(row)
        out[key] = res
    out["B_density_ratio"] = out["Sloan"][0]["B_density"] / out["Sloan"][1]["B_density"]
    # With either BOSS or DESI night deleted the remaining night's
    # absolute velocity is absorbed by its instrument offset.
    jk = []
    for night in np.unique(np.floor(x.time)):
        s = x[np.floor(x.time) != night]
        order = broad(s, high=2, n=12, os=6)
        u = order[0][0]
        jk.append([night, u[0], amp(u), order[1][0][0], order[1][2] - order[0][2]])
    out["omit"] = jk
    k = out["all"][0]
    err = np.std(np.array(jk)[:, 1:3], axis=0) * np.sqrt(len(jk) - 1)
    out["night_se"] = err.tolist()
    f = 1.03615e-7 * k["K"] ** 3 * k["P"] / 1440
    out["f"] = f
    out["minimum"] = brentq(lambda m: m**3 / (m + 0.362) ** 2 - f, 0.01, 2)
    out["minimum_by_primary"] = {
        str(m1): brentq(lambda m: m**3/(m+m1)**2-f, .01, 2) for m1 in (.321, .362, .403)
    }
    out["early"] = early_test(x, early, k)
    out["eccentric"] = eccentric(x, k)
    return out


def run():
    writing = "--write" in sys.argv
    full = "--full" in sys.argv
    if writing and "--prepared" not in sys.argv:
        from clocks import prepare, search

        rv = prepare()
        cat = pd.read_csv(C / "targets.csv")
        cat.merge(
            search(rv, rv.id.unique(), "final.csv"), how="left", on=["id", "name"]
        ).to_csv(HERE / "sample.csv", index=False)
        rv.to_csv(HERE / "velocities.csv.gz", index=False)
        b = pd.read_csv(C / "legacy.csv").query("good").assign(old=False)
        d = split(rv)
        early = pd.read_csv(C / "early.csv").query("good").assign(old=False)
        pd.concat([d, b, early])[
            ["time", "s", "v", "err", "site", "old", "original", "sigma"]
        ].to_csv(HERE / "epochs.csv", index=False)
    x = pd.read_csv(HERE / "epochs.csv")
    rv = pd.read_csv(HERE / "velocities.csv.gz")
    cat = pd.read_csv(HERE / "sample.csv")
    assert (
        len(cat) == cat.id.nunique() == 95 and cat.n.count() == 85 and len(rv) == 1684
    )
    assert len(x) == 63 and x.site.eq("I").sum() == 3 and x.old.sum() == 35 and len(x.query('site=="B"')) == 6
    np.testing.assert_allclose(
        x.iloc[:54][["time", "v", "err"]],
        rv.query('name=="J0852+5142"')[["time", "v", "err"]],
    )
    assert {"desi", "desi_used"} <= set(cat)
    assert cat.desi_used.sum() <= rv.site.eq("D").sum()
    out = audit(x, writing or full)
    print(
        "night errors",
        out["night_se"],
        "mass function",
        out["f"],
        "minimum",
        out["minimum"],
    )
    for k in ("DR19", "modern", "all", "night25"):
        print(
            k,
            [(round(float(u["P"]), 3), round(float(u["chi"]), 2)) for u in out[k][:3]],
        )
    for k in BENCH if not full else cat[cat.n.notna()].name:
        d = rv[rv.name == k]
        _, p = fit(d)
        assert abs(cat[cat.name == k].iloc[0].p - p[0][0]) < 0.001
    if full or writing:
        sims = pd.concat([calibrate(rv[rv.name == s]) for s in BENCH])
        out["calibration"] = [
            int(t)
            for t in [
                (sims.query("truth==0").gain > 45).sum(),
                (sims.query("truth>0").gain > 45).sum(),
                (
                    (sims.gain > 45)
                    & (abs(sims.recovery - sims.truth) < 0.01 * sims.truth)
                ).sum(),
            ]
        ]
        assert out["calibration"] == [0, 232, 161]
    if writing:
        (HERE / "checks.json").write_text(
            json.dumps(out, indent=1, allow_nan=False) + "\n"
        )
    else:
        ref = json.loads((HERE / "checks.json").read_text())
        for key in ["all", "modern", "Sloan", "DR19", "night25", "formal"]:
            for i in range(2):
                for col in ["P", "Perr", "K", "chi", "B", "D"]:
                    np.testing.assert_allclose(
                        out[key][i][col], ref[key][i][col], atol=0.03
                    )
        for key in ("BOSS", "DESI", "f", "minimum", "eccentric", "B_density_ratio"):
            np.testing.assert_allclose(out[key], ref[key], atol=0.001, rtol=1e-4)
        for key in ("0", "20", "50"):
            np.testing.assert_allclose(out["early"][key], ref["early"][key], atol=0.002)
        for mode in (2791, 2958, 948):
            actual, recorded = [min(z["DR19"], key=lambda r:abs(r["P"]-mode)) for z in (out,ref)]
            np.testing.assert_allclose(actual["later_fixed_chi"], recorded["later_fixed_chi"], atol=0.01)
        assert out["BOSS"][0] < 0 and out["DESI"][0] < 0
        assert out["Sloan"][0]["B"][0] < 0 < out["Sloan"][1]["B"][0]
        assert all(r["D"][0] < 0 for r in out["Sloan"][:2])
        np.testing.assert_allclose(out["all"][0]["Perr"], ref["all"][0]["Perr"], atol=1e-5)
        np.testing.assert_allclose(out["omit"], ref["omit"], atol=0.01)
    import boss, lamost
    from forecast import challenge

    boss.replay()
    transfer = challenge(x, out)
    lam = lamost.replay(x, out)
    if writing or "--figure" in sys.argv:
        from plot import plot

        plot(x, lam, transfer)
    print("OK")


if __name__ == "__main__":
    run()
