"""Offline numerical audit. No network code or access to the working cache."""

import argparse
import csv
import hashlib
import io
from pathlib import Path

import numpy as np
from compare import fit_stats, pool, profile, red_dwarfs, stress
from controls import calibrate, describe
from dynamics import check, estimates, future, joint, masses, rvs_test
from numpy.testing import assert_allclose as same
from sky import BENCH, MEMBERS, D, basis, load, predict, predictions, scan, solve, table
from velocities import ellipse, velocity

CASES = [4348, 4581, 4970, 5434, 8104]
REASON = {
    1366: "nonmember, no orbit",
    4290: "trend, no orbit",
    4306: "no orbit",
    5020: "38000 d arc",
    451: "foreground",
    1888: "2026 nonmember",
    4230: "0.456 d unresolved",
    4540: "candidate, projection boundary",
    5325: "RV eccentricity boundary",
    5671: "yellow straggler",
    5078: "SB2",
    7782: "nonmember SB2",
}


def ledger(d, p, controls):
    out = io.StringIO()
    w = csv.writer(out, lineterminator="\n")
    w.writerow(
        "wocs,gaia_id,group,decision,N_AL,blind_d,blind_gain,control_template,control_gain,wiyn_n,K_W,K_sigma,ratio,ratio_rms,f_Msun,primary,m2,m2_p16,m2_p84".split(
            ","
        )
    )
    ctrl = {int(v[0]): v for v in controls}
    for k, row in d.items():
        test = "control" in row
        if test:
            _, tag, _, period, delta, _, fix, _ok, _dg = ctrl[k]
            tail = [int(tag), round(fix, 2)]
            why = {4535: "sky orbit and WIYN support", 4661: "no WIYN support"}.get(k, "no pass")
        else:
            period, delta, _ = scan(np.array(row["al"]))
            tail = ["", ""]
            why = REASON.get(k, "retained" if k in CASES else "low precision")
        vals = [""] * 9
        if k in p and k != 5325:
            f = p[k]
            mf, m, r, err = fit_stats(row, f)
            K = f["z"][:, 5]
            vals = [
                *np.round([K[0], np.std(K[1:]), r[0], np.hypot(err, r[0] * 0.073 / D), mf[0]], 4),
                row.get("primary", [""])[0],
                "",
                "",
                "",
            ]
            if k in (4230, 4540):
                # A sub-resolution signal and a boundary fit. Neither has
                # an interpretable speed ratio. Keep the raw forecast intact.
                vals[2:4] = ["", ""]
            if k in CASES:
                vals[-3:] = np.round([m[0], *np.percentile(m[1:], [16, 84])], 4)
                u = m[1:]
                tails = np.array([sum(np.isinf(u)), sum(u>=1.1), np.percentile(u,95)])
                print("mass tails", k, len(u), tails)
                assert len(u) == 1024
                same(tails[:2], {5434:[48,50],8104:[25,51],4348:[15,19]}.get(k,[0,0]))
        w.writerow(
            [
                k,
                row["sid"],
                "control" if test else row["quality"],
                why,
                len(row["al"]),
                round(period, 2),
                round(delta, 2),
                *tail,
                len(row.get("vel", [])) or "",
                *vals,
            ]
        )
    return out.getvalue()


def compare_csv(text, path, atol):
    got = list(csv.reader(io.StringIO(text)))
    ref = list(csv.reader(Path(path).read_text(encoding="utf8").splitlines()))
    assert len(got) == len(ref)
    for a, b in zip(got, ref, strict=True):
        assert len(a) == len(b)
        for field, v, u in zip(ref[0], a, b, strict=True):
            if v != u:
                assert "." in v and "." in u, (v, u)
                # At 0.456 d the unresolved sky noise is amplified by 1/P.
                # On Linux and Windows it differs by 0.054 km/s vs 1352 rms.
                short = a[0] == "4230" and field in {"K_pred_kms", "rms_kms"}
                same(float(v), float(u), rtol=1e-6, atol=0.1 if short else atol)


def physics(d, p):
    # Physical units and sign checks. dV/dt is proportional to the RV shape.
    z = np.array([[993.0, 0.2, 0.67, -0.34]])
    t = np.arange(55000, 59000, 19.0)
    fd = (ellipse(t + 0.0001, z)[1] - ellipse(t - 0.0001, z)[1]) / 0.0002
    same(fd * 993.0 / (2 * np.pi) * np.sqrt(1 - 0.67**2 - 0.34**2), velocity(t, z), atol=2e-7)
    x = np.array(d[4970]["al"])
    x[:, 3] = x[:, 4] * (basis(x, z)[0] @ np.array([0.3, 0.4, -0.15, -0.2])) + x[:, 2] * 0.6
    a, c, _, _ = solve(x, z)
    same([a[0], c[0]], [0.5, -0.5], atol=0.0001)
    assert np.isinf(masses(900, 0.2, 5, 1.0, 1.3)[1])
    for k in BENCH:
        P, g, _ = scan(np.array(d[k]["al"]))
        assert abs(P / d[k]["shape"][0] - 1) < 0.03 and g > 340
    same([p[k]["K"][0] for k in CASES], [6.719, 8.042, 7.354, 7.643, 6.211], atol=0.002)
    assert [k for k in MEMBERS if p[k]["ok"]] == CASES
    same(pool(p, CASES)[:3], [0.9663, 0.0593, 0.0708], atol=0.0004)
    for k in CASES:
        f = p[k]
        row = d[k]
        mf, m, R, err = fit_stats(row, f)
        inc = 1 - f["c"][0] ** 2
        same(mf[0], m[0] ** 3 * inc**1.5 / (m[0] + row["primary"][0]) ** 2, atol=1e-11)
        assert 0.49 < m[0] < 0.57
        assert predict(k, row, block=365.25)["ok"]
        print(
            "WOCS",
            k,
            "stress",
            stress(row, f).round(3),
            "mean / mass",
            round(R[0], 3),
            round(m[0], 3),
        )
    samps = CASES + [2679, 4589, 5350, 5379]
    for keys in [CASES, [4581, 4970], CASES + [1888, 5671], samps]:
        print("pool", keys, pool(p, keys).round(4))
    for k in CASES:
        a = pool(p, [j for j in CASES if j != k])
        assert 0.958 < a[0] < 0.983 and a[4] > 2.8
    for dist in [1.70, 1.92, 2.02]:
        print("kpc", dist, pool(p, CASES, dist).round(3))
    print("foreground", p[451]["K"][0] / p[451]["z"][0, 5] / D / (d[451]["px"][0] + 0.055))


def extra(d, p):
    for k in [4535, 4661]:
        row = d[k]
        j, parts = check(row)
        counts = [int(check(row, 53000 + delta)[0][6]) for delta in (0, 91, 182, 274)]
        print("secondary checks", k, j.round(4), parts, counts)
        if k == 4535:
            same(j[:5], [6.989, -5.941, 5.597, 9.765, 3.836], atol=0.002)
            assert counts == [1599, 330, 36, 210] and all(a < 0 for _, a in parts)
        else:
            assert min(j[3:5]) > j[2] and counts[0] == 36
    row = d[4535]
    u = np.array(row["vel"])[:, 0]
    drops = np.stack([joint(row, drop=t)[0] for t in sorted(set(np.floor((u - 53000) / 365.25)))])
    print("4535 year drops", drops.min(0).round(3), drops.max(0).round(3))
    assert drops[:, 0].min() > 985 and drops[:, 0].max() < 993
    # Recheck the independent RVS freeze directly against the signed journal rows.
    lines = Path("JOURNAL.md").read_text(encoding="utf8").split("## Supplement")[-1].splitlines()
    for k in CASES + [4535]:
        row = d[k]
        info, se, m, draws = estimates(row)
        trial = profile(row)
        print(
            "joint",
            k,
            info.round(3),
            se[[0, -1]].round(3),
            m.round(3),
            "fixed mass costs",
            trial.round(2),
        )
        assert trial[-1] > 10.0
        if k == 4535:
            z = joint(row)[1]
            for floor, period in ((2.0, 992.03), (5.8, 988.26)):
                alternative = joint(row, control_floor=floor)[0]
                same(alternative[[0, 6]], [period, 0.45], atol=0.01)
            dates = future(z, draws)
            same(dates[0], [-33.3, -45.5, -12.2], atol=0.08)
            print("March 15, 2027 and 2028, difference, 95% model bounds", dates.round(2))
            same(info[[0, 4, 6]], [990.096, -6.280, 0.450], atol=0.004)
            assert abs(joint(row, robust=True)[0][0] - info[0]) < 1
        else:
            z = p[k]["z"][0]
        frozen = next(l for l in lines if l.startswith(f"|{k}|"))
        same(
            np.r_[z[:4], z[-1]],
            np.array(frozen.replace("−", "-").split("|")[2:-1], float),
            rtol=0,
            atol=2e-5,
        )
        test = rvs_test(row, z, z[-1])
        print(
            "Gaia RVS",
            k,
            len(row["rvs"]),
            row["rvs_total"],
            test.round(3) if test is not None else "no usable test",
        )
        if k in [4581, 4970]:
            same(test[3], 6.048 if k == 4581 else 0.08795, atol=0.001)
        else:
            assert not row["rvs"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure")
    parser.add_argument("--export", help="Write a new ledger outside the reference files")
    opt = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Use Python without -O")
    assert (
        hashlib.sha256(Path("observations.json.gz").read_bytes()).hexdigest()
        == "5f1c4d39b7925c2e63ea0737032d5925e92a24b9b1ee0fb19adaf68e2a90ccaf"
    )
    d = load()
    assert len(set(r["sid"] for r in d.values())) == 63
    assert sum(len(r["al"]) for r in d.values()) == 5081
    from dynamics import rotation_check, same_scale
    assert {k for k in [*MEMBERS,4535] if "mass_bounds" not in d[k]} == {5325,8104}
    same(rotation_check(d[4535]), [.6564393,.72193,.22599], atol=.0001)
    p = predictions(d)
    compare_csv(table(d, p), "forecast.csv", 0.00011)
    physics(d, p)
    lines, comparison = red_dwarfs(d, p)
    print("ordinary G/Ks, speed ratio, relative K", lines.round(5), "mean, costs", comparison)
    same(lines[:, 1], [0.02718, 0.03782, 0.03712, 0.14981], atol=0.00002)
    same(lines[:, 3], [32.151, 26.249, 28.640, 15.418], atol=0.002)
    same(comparison, [0.9802, 0.73, 0.76, 14.54], atol=0.006)
    same([red_dwarfs(d, p, m)[1][0] for m in [-0.5, 0.5]], [0.9686, 0.9875], atol=0.0001)
    row, period = d[4535], rotation_check(d[4535])[0]
    alias = joint(row, rotation=period)[0]
    same(alias[7]/abs(alias[4]), 1.977, atol=0.002)
    dark = np.array([same_scale(row, r) for r in (None, period)])
    same(dark[:, 2:], [[0.4861, 56.424], [0.4691, 51.927]], atol=0.002)
    bracket = [same_scale(row, period, dist)[2] for dist in (1.70, 1.92)]
    same(bracket, [0.4357, 0.4972], atol=0.0001)
    print("4535 tied-scale orbit, with rotation, mass sensitivity", dark, bracket)
    extra(d, p)
    controls, sims = calibrate(d)
    describe(controls, sims)
    assert len(controls) == 42 and not controls[:, 7].any()
    assert set(controls[controls[:, 4] >= 25, 0]) == {4535, 4661}
    assert [sum(sims[sims[:, 2] == a, 6]) for a in (1.0, 0.7)] == [220, 167]
    text = ledger(d, p, controls)
    if opt.export:
        with open(opt.export, "x", encoding="utf8", newline="") as f:
            f.write(text)
    compare_csv(text, "ledger.csv", 0.00011)
    if opt.figure:
        from plot import draw

        if Path(opt.figure).resolve() == Path("donors.png").resolve():
            raise ValueError("Use a separate output path for figure verification")
        draw(opt.figure, d, p)
        from PIL import Image

        with Image.open(opt.figure) as generated, Image.open("donors.png") as reference:
            diff = np.abs(
                np.array(generated.convert("RGBA"), dtype=np.int16)
                - np.array(reference.convert("RGBA"), dtype=np.int16)
            )
            print(
                "Figure pixels changed vs committed rendering", int((diff > 0).any(axis=-1).sum())
            )
            assert diff.mean() < 1.0, "Check plotting environment or unexpected visual changes"
    print(
        "PASS • 21 historical systems + 42 controls, 5 frozen comparisons, 2 control orbits, 6 RVS forecasts, 756 injections"
    )


if __name__ == "__main__":
    main()
