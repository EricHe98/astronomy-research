"""Post-screen tests. All results written in one machine-readable record."""

import json
import re
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from archive import P, S, sha
from astropy.io import fits
from follow import Z
from orbits import design, estimate, marginal, observations, scan
from scipy.optimize import brentq
from smear import compare
from velocities import read

KEY = 3076962575704962176
HERE = Path(__file__).parent
BANDS = [(18, 60), (60, 360), (360, 2880)]
# Give all five early clocks room to move. Also test the full printed rounding interval.
OLD = (62.568, 62.712)


def trial(d, bands=BANDS, n=32):
    best, null = scan(d, n, bands)
    for group in best:
        row = group[0]
        assert abs(estimate(d, row[0])["chi2"] - row[1]) < 1.0e-5
    print(len(d), [round(z[0][0], 6) for z in best], flush=True)
    return dict(N=len(d), flat=null, peaks={str(b): z[:4] for b, z in zip(bands, best)})


def historical(d):
    f = Z / "sin.zip"
    assert sha(f) == "342d941189ad690fd8f5eeeb7c72a11c6d6e6dbb3df43a87a461c28b716fdfbb"
    with zipfile.ZipFile(f) as z:
        old = sorted([x for x in z.namelist() if "083107.92" in x and x.endswith(".pdf")])
    assert len(old) == 5
    tests = []
    for path in old:
        p = float(re.search(r"_period_(.*?)_rank", path)[1]) * 1440
        row = scan(d, 48, [(p - 0.144, p + 0.144)])[0][0][0]
        tests.append(
            dict(path=path, minutes=p, fixed_chi2=estimate(d, p)["chi2"], within_0p144=row)
        )
    return tests


def forecast(x, other):
    # DESI-only fit carried to Sloan with only a freely estimated zero point there.
    p = x["P"]
    c = x["coef"][:2]
    X = design(other, p)
    h = 1.0e-7
    partial = (design(other, p + h) - design(other, p - h)) @ c / (2 * h)
    jac = np.column_stack([X, np.zeros(len(X)), partial])
    model = X @ c
    V = jac @ x["cov"] @ jac.T + np.diag(other.e.to_numpy() ** 2)
    W = np.linalg.inv(V)
    one = np.ones(len(X))
    r = other.v.to_numpy() - model
    gamma = (one @ W @ r) / (one @ W @ one)
    return dict(
        P=p,
        pred=model + gamma,
        model_sd=np.sqrt(np.diag(V) - other.e.to_numpy() ** 2),
        fitted_offset=gamma,
        chi2=(r - gamma) @ W @ (r - gamma),
        dof=len(r) - 1,
    )


def rival_tests(d):
    ss = d.query('site=="APO"')
    des = d.query('site=="KITT"')
    assert len(ss) == 6 and len(des) == 13
    b = BANDS + [OLD, (60, 65), (33.69, 76.61)]
    overview = {
        "joint": trial(d, b),
        "DESI": trial(des, b),
        "Sloan": trial(ss, b),
        "SV1": trial(des[des.exp < 90000], b),
        "excluding_SV1": trial(d[d.exp > 90000], b),
    }
    for k in ["published", "no_alpha", "alpha", "blue", "red"]:
        overview[k] = trial(observations(KEY, k))
    wide = observations(KEY, "raw", 30)
    overview["floor30"] = trial(wide, b)
    overview["one_gamma"] = trial(d.assign(site="shared"))
    overview["double_sampling"] = trial(d, BANDS, 64)

    def group(name, band):
        return overview[name]["peaks"][str(band)]

    p = group("joint", BANDS[1])[0][0]
    assert abs(group("double_sampling", BANDS[1])[0][0] - p) < 1.0e-6
    assert abs(group("double_sampling", BANDS[0])[0][1] - group("joint", BANDS[0])[0][1]) < 1.0e-4
    vel = estimate(d, p)
    forecasts = [forecast(estimate(des, r[0]), ss) for r in group("DESI", BANDS[1])[:3]]
    n = np.floor(d.t).astype(int)
    deletions = {}
    for night in sorted(n.unique()):
        r = trial(d[n != night], BANDS[:2], 32)
        deletions[str(night)] = r["peaks"]
    vals = np.array([r[str(BANDS[1])][0][::2] for r in deletions.values()])
    jk = np.sqrt((len(vals) - 1) * np.var(vals, axis=0))
    models = {}
    for k, a, j, rate in [
        ("standard", d, 0, 48),
        ("refined", d, 0, 96),
        ("floor30", wide, 0, 48),
        ("night20", d, 20, 48),
        ("DESI", des, 0, 48),
    ]:
        models[k] = marginal(a, rate, j)
        print("marginal", k, models[k]["within_intermediate"], flush=True)
    changes = {
        k: abs(v - models["standard"]["log_BF"][k]) for k, v in models["refined"]["log_BF"].items()
    }
    assert max(changes.values()) < 0.01
    cmp = {
        "best": vel,
        "best_short": estimate(d, group("joint", BANDS[0])[0][0]),
        "rounded_paper": estimate(d, group("joint", OLD)[0][0]),
        "Sloan_best": estimate(ss, group("Sloan", BANDS[1])[0][0]),
        "Sloan_paper": estimate(ss, group("Sloan", OLD)[0][0]),
        "floor30": estimate(wide, group("floor30", BANDS[1])[0][0]),
    }
    return dict(
        overview=overview,
        night_removals=deletions,
        jackknife_P_K=jk,
        DESI_to_Sloan=forecasts,
        integrated=models,
        log_integral_change=changes,
        fits=cmp,
        jiang=historical(d),
        nominal_data=d.to_dict("records"),
    )


def physical(k, p, dk, dp, conservative):
    GM = 1.3271244e11
    R = 695700.0
    star = 0.188

    def mf(k, p):
        return p * 60 * k**3 / (2 * np.pi * GM)

    def root(f, m):
        return brentq(lambda b: b**3 / (m + b) ** 2 - f, 1.0e-6, 5)

    def roche(q):
        return 0.49 * q ** (2 / 3) / (0.6 * q ** (2 / 3) + np.log1p(q ** (1 / 3)))

    def rad(m, g):
        return np.sqrt(GM * m / (10**g * 1.0e-5)) / R

    def separation(m, b, p):
        return (GM * (m + b) * (p * 60 / (2 * np.pi)) ** 2) ** (1 / 3)

    f = mf(k, p)
    out = []
    plx = pd.read_csv(Z / "J0831_gaia4.csv").parallax.iloc[0]
    for b in [root(f, star), 0.3, 0.6, 1.2]:
        si = min(1.0, (f * (star + b) ** 2 / b**3) ** (1 / 3))
        a = separation(star, b, p)
        # Circular point masses. Time to zero separation is a comparison scale only.
        c = 299792.458
        chirp = (star * b) ** 0.6 / (star + b) ** 0.2
        gw_f = 2 / (60 * p)
        dist = 3261.56 / plx * 9.46073e12
        out.append(
            dict(
                M2=b,
                gw_mHz=1000 * gw_f,
                face_on_h=4 * (GM * chirp) ** (5 / 3) * (np.pi * gw_f) ** (2 / 3) / (c**4 * dist),
                gw_time_Myr=5 * c**5 * a**4 / (256 * GM**3 * star * b * (star + b)) / 31557600e6,
                i=np.degrees(np.arcsin(si)),
                a_km=a,
                lobe1_Rsun=roche(star / b) * a / R,
                lobe2_Rsun=roche(b / star) * a / R,
                ellipsoidal_mmag=[
                    1086 * 1.5 * (b / star) * (rad(star, g) * R / a) ** 3 * si**2
                    for g in [5.93, 5.76]
                ],
            )
        )
    a = pd.read_csv(Z / "J0831_gaia4.csv")
    assert len(a) == 1 and a.source_id.iloc[0] == KEY
    gaia = (
        a[
            "parallax parallax_error tentative_parallax_bias ruwe ipd_frac_multi_peak phot_g_mean_mag bp_rp phot_variable_flag".split()
        ]
        .iloc[0]
        .to_dict()
    )
    pl = gaia["parallax"]
    near = pd.read_csv(Z / "J0831_near.csv")
    target = near.loc[near.source_id == KEY].iloc[0]
    near["sep_arcsec"] = (
        np.hypot((near.ra - target.ra) * np.cos(np.deg2rad(target.dec)), near.dec - target.dec)
        * 3600
    )
    near.source_id = near.source_id.astype(str)
    return dict(
        Gaia4=gaia,
        distance_ly=3261.56
        / np.array(
            [
                pl,
                pl + gaia["parallax_error"],
                pl - gaia["parallax_error"],
                pl - gaia["tentative_parallax_bias"],
            ]
        ),
        neighbors=near.to_dict("records"),
        M_G_no_extinction=gaia["phot_g_mean_mag"] + 5 * np.log10(pl) - 10,
        f=f,
        bracket_f=[mf(k - dk, p - dp), mf(k + dk, p + dp)],
        broad_f=[mf(k - conservative, 80.85), mf(k + conservative, 91.12)],
        broad_min_M2=[
            root(mf(k - conservative, 80.85), 0.15),
            root(mf(k + conservative, 91.12), 0.24),
        ],
        min_M2_extremes=[root(mf(k - dk, p - dp), 0.15), root(mf(k + dk, p + dp), 0.24)],
        radius_Rsun=[rad(star, g) for g in [5.93, 5.76]],
        cases=out,
        beaming_mmag=1086 * 2 * k / 299792.458,
        radial_pulsation_excursion_km=k * p * 60 / (2 * np.pi),
        rotation_eq_kms=[2 * np.pi * rad(star, g) * R / (60 * p) for g in [5.93, 5.76]],
    )


def profiles():
    q = pd.read_parquet(P / "sample.parquet").query("source_id==@KEY").iloc[0]
    seq = read(S / q.FILE, q)
    return [compare(seq, p, True) for p in [85.679271, 62.712, 19.183822, 80.85449, 91.11641]]


def audit():
    x = pd.read_csv(P / "outcomes.csv", dtype={"source_id": str})
    alerts = x.loc[x.alert].copy()
    assert len(alerts) == 4
    v = pd.read_csv(P / "hunt_measured.csv")
    rows = v[v.exp.isin([332374, 332375]) & (v.tag == "70d23531381c5c9c")]
    assert len(rows) == 2
    frame = rows.file.iloc[0]
    sky = {}
    with fits.open(S / frame) as h:
        for ext in h[5:]:
            w = 10.0 ** ext.data["loglam"]
            f = ext.data["flux"][abs(w - 6564.614) < 30]
            sky[str(ext.header["EXPOSURE"])] = [float(np.median(f)), float(max(f))]
    proj = pd.read_csv(P / "priority.csv").drop_duplicates("tag")
    return dict(
        alerts=json.loads(alerts.to_json(orient="records", double_precision=13)),
        outside_DR19=int(proj.eta.isna().sum()),
        Halpha_flux_median_max=sky,
        J1926=rows[["exp", "v", "omit0"]].to_dict("records"),
        J0657=trial(observations(3101596034218137728)),
        J0831_lines=v[v.tag == "df217481463261d2"]["exp v0 v1 v2 v3 omit0".split()].to_dict(
            "records"
        ),
    )


def output(r):
    here = HERE / "evidence.json"
    here.write_text(
        json.dumps(r, allow_nan=False, indent=2, default=lambda a: a.tolist()) + "\n",
        encoding="utf8",
        newline="\n",
    )
    print("record", sha(here))


def main():
    r = json.loads((P / "verified_hunt.json").read_text())
    assert all(sha(P / k) == v for k, v in r["hashes"].items())
    r["screen"] = audit()
    d = observations(KEY, "raw")
    r["J0831"] = rival_tests(d)
    v = r["J0831"]["fits"]["best"]
    q = observations(3101596034218137728)
    r["screen"]["J0657_period_tests"] = {
        str(p): estimate(q, p)["chi2"] for p in [187.251, 93.6255, 374.502]
    }
    r["screen"]["J0657_DR4_class"] = pd.read_csv(
        Z / "J0657_gaia4.csv"
    ).phot_variable_best_class.iloc[0]
    r["physical"] = physical(
        v["K"], v["P"], v["err_K"], v["err_P"], r["J0831"]["fits"]["floor30"]["err_K"]
    )
    r["pixel_test"] = profiles()
    r["photometry"] = {p.stem: json.loads(p.read_text()) for p in sorted(Z.glob("J*_test.json"))}
    files = [
        "J0831_gaia4.csv",
        "J0831_gaia.csv",
        "J0831_ztf.csv",
        "J0831_near.csv",
        "J0657_gaia.csv",
        "sin.zip",
        "desi.tsv",
        "desi_lines.csv",
        "extra.csv",
        "simbad0.csv",
        "objects.csv",
        "nearby.csv",
        "J0657_gaia4.csv",
    ]
    if (Z / "J0657_ztf_test.json").exists():
        files.append("J0657_ztf.csv")
    r["followup_hashes"] = {k: sha(Z / k) for k in files}
    r["extra_sloan"] = {k: sha(S / k) for k in pd.read_csv(Z / "extra.csv").file.unique()}
    assert len(r["photometry"]) == 4
    r["broadening"] = pd.read_csv(P / "broadening.csv").drop(columns=["widths"]).to_dict("records")
    r["desi_hashes"] = dict(line.split() for line in (Z / "desi.tsv").read_text().splitlines())
    assert len(r["desi_hashes"]) == 26
    assert all(sha(Z / f) == v for f, v in r["desi_hashes"].items())
    output(r)


if __name__ == "__main__":
    main()
