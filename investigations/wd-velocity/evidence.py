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


def jiang_replay(d):
    """Replicate the published convention first, then change times/estimator explicitly."""
    import requests
    from desi import WD, desi

    def table(n, total):
        file = Z / f"jiang_b{n}.tsv"
        if not file.exists():
            response = requests.get(
                "https://vizier.idia.ac.za/viz-bin/asu-tsv",
                params={
                    "-source": f"J/A+A/699/A212/tableb{n}",
                    "-out.all": 1,
                    "-out.max": "unlimited",
                },
                timeout=90,
            )
            response.raise_for_status()
            assert WD in response.text
            file.write_bytes(response.content)
        rows = [
            line.split("\t")
            for line in file.read_text(encoding="utf8").splitlines()
            if line and not line.startswith("#")
        ]
        full = pd.DataFrame(rows[3:], columns=rows[0])
        assert len(full) == total and full.recno.is_unique
        target = full.loc[full.WDJname == WD].drop(columns="WDJname").apply(pd.to_numeric)
        return target

    obs = table(1, 381).sort_values("MJD").copy()
    candidates = table(3, 165).sort_values("Rank")
    assert obs.recno.tolist() == [27, 22, 28, 26, 25, 24, 23] and candidates.Rank.tolist() == [
        1,
        2,
        3,
        4,
        5,
    ]
    # These are start times. IDs come from a unique DR1 exposure within 0.1 s.
    catalog = desi()
    offsets = (obs.MJD.to_numpy()[:, None] - catalog.MJD.to_numpy()) * 86400
    idx = np.abs(offsets) < 0.1
    assert np.all(idx.sum(1) == 1) and np.max(idx.sum(0)) == 1
    obs["exp"] = catalog.EXPOSURE.to_numpy()[idx.argmax(1)]
    obs["start_residual_s"] = offsets[idx]
    obs["duration_s"] = catalog.EXPTIME.to_numpy()[idx.argmax(1)]
    mask = (d.site == "KITT") & d.exp.isin(obs.exp)
    assert d.exp[mask].tolist() == obs.exp.tolist() and len(obs) == 7
    np.testing.assert_allclose(d.loc[mask, "s"], obs.duration_s)
    assert d.loc[(d.site == "KITT") & (d.exp < 90000) & ~mask, "exp"].tolist() == [82484]
    with fits.open(Z / "cframe-b1-00082477.fits.gz") as hd:
        header = hd[0].header
        assert (
            header["EXPID"] == 82477
            and abs(header["EXPTIME"] - obs.loc[obs.exp == 82477, "duration_s"].item()) < 0.1
        )
        exposure_header_s = header["EXPTIME"]
    ph = 2 * np.pi * (obs.MJD.to_numpy() - obs.MJD.min()) / candidates.Per.iloc[-1]
    X = np.column_stack([np.cos(ph), np.sin(ph), np.ones(len(obs))])
    v, e = obs.RV.to_numpy(), obs.e_RV.to_numpy()
    b = np.linalg.lstsq(X / e[:, None], v / e, rcond=None)[0]
    k = np.hypot(*b[:2])
    r2 = 1 - np.sum((v - X @ b) ** 2) / np.sum((v - v.mean()) ** 2)
    assert abs(k - candidates.K.iloc[-1]) < 1.0e-5 and round(r2, 4) == candidates.R2.iloc[-1]
    # The remaining tests use the same midpoint, averaging, error floor and
    # separate instrument constants as the main comparison. Preserve quoted RVs.
    substitute = d.loc[mask].copy()
    substitute.v = v
    substitute.e = np.hypot(e, 15.0)
    bands = [(18, 60), (60, 360), OLD, (85.675, 85.685), (137.955, 137.975)]
    return dict(
        catalog="J/A+A/699/A212",
        WDJname=WD,
        velocities=obs.to_dict("records"),
        header_82477_s=exposure_header_s,
        excluded_from_table=[82484],
        periods=candidates.to_dict("records"),
        fig12=dict(rank=5, K=k, R2=r2, coef=b, model=X @ b),
        nonoverlap=trial(d.loc[~mask], bands),
        published_plus_sloan=trial(
            pd.concat([substitute, d[d.site == "APO"]]).sort_values("t"), bands
        ),
        published_seven=trial(substitute, bands),
        sv1_eight=trial(d[(d.site == "KITT") & (d.exp < 90000)], bands),
    )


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
        "excluding_SV1": trial(d[(d.site == "APO") | (d.exp > 90000)], b),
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
        jiang_replay=jiang_replay(d),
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
                contact_period_min=[
                    p * (rad(star, g) * R / (a * roche(star / b))) ** 1.5 for g in [5.93, 5.76]
                ],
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
    near = pd.read_csv(Z / "J0831_near.csv", dtype={"source_id": str})
    assert near.source_id.is_unique and near.source_id.str.fullmatch(r"\d+").all()
    target = near.loc[near.source_id == str(KEY)].iloc[0]
    near["sep_arcsec"] = (
        np.hypot((near.ra - target.ra) * np.cos(np.deg2rad(target.dec)), near.dec - target.dec)
        * 3600
    )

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
        low_min_M2_fixed=root(mf(k - conservative, p), 0.15),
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


# Extension: retrospective validation
def high_lines(d, periods):
    """Disjoint wavelength pixels in the same exposures. Compare fixed velocity waveforms."""
    from desi import desi, get
    from orbits import design
    from scipy.interpolate import CubicSpline
    from scipy.ndimage import median_filter
    from scipy.optimize import minimize_scalar
    from velocities import C, gain

    q = pd.read_parquet(P / "sample.parquet").query("source_id==@KEY").iloc[0]
    spectra = {}
    with fits.open(S / q.FILE) as h:
        assert int(h[2].data[0]["SDSS_ID"]) == q.sdss_id
        epochs = {}
        for ext in h[5:]:
            a = ext.data
            w = 10 ** a["loglam"].astype(float)
            y = a["flux"].astype(float)
            iv = a["ivar"].astype(float)
            ok = (iv > 0) & np.isfinite(w + y + iv) & ((y - median_filter(y, 5)) ** 2 * iv < 64)
            key = ("APO", int(ext.header["EXPOSURE"]))
            start = ext.header["TAI-BEG"]
            assert abs(epochs.setdefault(key, start) - start) < 2
            spectra.setdefault(key, []).append((w[ok], y[ok], iv[ok]))
    for row in desi().itertuples():
        _, _, num, _, spec = get((row, "b"))
        assert ("KITT", num) not in spectra
        spectra["KITT", num] = [spec]
    assert len(spectra) == len(d) == 19
    grid = np.arange(-900.0, 901.0, 10.0)
    # Template velocities, without either absolute instrumental level.
    templates = {str(p): design(d, p) @ estimate(d, p)["coef"][:2] for p in periods}
    templates["stationary"] = np.zeros(len(d))
    out = {}
    for label, rest, half in [
        ("Hepsilon", 3971.20, 22.0),
        ("H8", 3890.158, 22.0),
        ("H9", 3836.479, 18.0),
    ]:
        for site in ["APO", "KITT"]:
            use = d.site.to_numpy() == site
            parts = []
            for num in d.exp.to_numpy()[use]:
                # As in velocities.read, choose the arm with most usable pixels in this line.
                w, y, iv = max(spectra[site, num], key=lambda a: np.sum(abs(a[0] - rest) < half))
                ok = abs(w - rest) < half
                assert ok.sum() >= 15 and np.max(w[ok]) < 3995
                parts.append((C * np.log(w[ok] / rest), y[ok], iv[ok]))
            fits_by_width = []
            for width in [400.0, 650.0, 900.0, 1250.0, 1700.0, 2300.0]:
                g = np.array([gain(*part, width, grid) for part in parts])
                fits_by_width.append((g.max(axis=1).sum(), width, g))
            _, width, g = max(fits_by_width, key=lambda row: row[0])
            curves = [CubicSpline(grid, v - v.max()) for v in g]

            def calc(vel):
                def cost(x):
                    return -sum(curve(x + v) for curve, v in zip(curves, vel))

                coarse = np.arange(-300, 301, 20.0)
                pk = coarse[np.argmin(cost(coarse))]
                sol = minimize_scalar(cost, bounds=(pk - 20, pk + 20), method="bounded")
                assert sol.success
                return dict(cost=sol.fun, offset=sol.x)

            test = {k: calc(temp[use]) for k, temp in templates.items()}
            out[site + "_" + label] = dict(
                width=width, N=len(parts), pixels=sum(len(v) for v, _, _ in parts), fits=test
            )
    scores = {k: sum(z["fits"][k]["cost"] for z in out.values()) for k in templates}
    pooled = {
        label: {
            p: sum(out[site + "_" + label]["fits"][p]["cost"] for site in ["APO", "KITT"])
            for p in templates
        }
        for label in ("Hepsilon", "H8", "H9")
    }
    return dict(lines=out, profile_cost=scores, pooled=pooled)


def eccentric(d, p):
    """Kepler velocity in eccentric longitude, with a separate mean per instrument."""
    from scipy.optimize import least_squares

    z = estimate(d, p)
    step, wt = np.polynomial.legendre.leggauss(17)
    times = (d.t.to_numpy()[:, None] - 59276) * 1440 + d.s.to_numpy()[:, None] * step / 120
    a, b, ga, gb = z["coef"]

    def velocity(x):
        delta, K, phase, h, k, A, B = x
        mean = 2 * np.pi * times / (p + delta) + phase
        F = mean.copy()
        for _ in range(11):
            F -= (F - mean - h * np.sin(F) + k * np.cos(F)) / (1 - h * np.cos(F) - k * np.sin(F))
        cf, sf = np.cos(F), np.sin(F)
        beta = 1 / (1 + np.sqrt(1 - h * h - k * k))
        X = (1 - beta * k * k) * cf + beta * h * k * sf - h
        return K * ((X / (1 - h * cf - k * sf) + h) @ (wt / 2)) + np.where(d.site == "APO", A, B)

    x0 = np.array([0.0, np.hypot(a, b), -np.arctan2(b, a), 0.0, 0.0, ga, gb])
    assert np.max(np.abs(velocity(x0) - z["model"])) < 1.0e-5

    def fun(x):
        return (velocity(x) - d.v.to_numpy()) / d.e.to_numpy()

    opts = []
    for h, k in [(0, 0), (0.28, 0.28), (-0.28, 0.28), (-0.28, -0.28), (0.28, -0.28)]:
        x = x0.copy()
        x[3:5] = [h, k]
        bound = 0.45 * p * p / (np.ptp(d.t.to_numpy()) * 1440)
        fit = least_squares(
            fun,
            x,
            bounds=(
                [-bound, 0, -20, -0.45, -0.45, -500, -500],
                [bound, 1500, 20, 0.45, 0.45, 500, 500],
            ),
            x_scale="jac",
            max_nfev=250,
        )
        if fit.success:
            opts.append(fit)
    sol = min(opts, key=lambda v: v.cost)
    return dict(
        seed_min=p,
        P=p + sol.x[0],
        K=sol.x[1],
        e=np.hypot(*sol.x[3:5]),
        h=sol.x[3],
        k=sol.x[4],
        chi2=2 * sol.cost,
        converged=len(opts),
        circular_chi2=z["chi2"],
    )


def challenges():
    # Reference the original, unaltered 19-row table. Never select frequencies using TESS.
    r = json.loads((HERE / "evidence.json").read_text(encoding="utf8"))
    x = r["J0831"]
    d = pd.DataFrame(x["nominal_data"])
    assert len(d) == 19 and np.allclose(d.v, observations(KEY, "raw").v)
    ps = [row[0] for row in x["overview"]["joint"]["peaks"]["(60, 360)"][:3]] + [
        x["fits"][k]["P"] for k in ("rounded_paper", "best_short")
    ]
    h = high_lines(d, ps)
    print("high lines", h["profile_cost"], flush=True)
    ecc = [eccentric(d, p) for p in ps]
    print("eccentric", [(v["P"], v["e"], v["chi2"]) for v in ecc], flush=True)
    (Z / "extra_lines.json").write_text(
        json.dumps(dict(high_lines=h, eccentric=ecc), allow_nan=False, indent=2),
        encoding="utf8",
        newline="\n",
    )


def predict_nights():
    """Held-night predictive densities relative to the same flat-velocity model."""
    r = json.loads((HERE / "evidence.json").read_text(encoding="utf8"))
    d = pd.DataFrame(r["J0831"]["nominal_data"])
    days = np.floor(d.t).astype(int)
    result = {}
    for name, frame, cor, rate in [
        ("base", d, 0.0, 48),
        ("skeptical", observations(KEY, "raw", 30), 20.0, 48),
    ]:
        full = marginal(frame, rate, cor)
        by = {}
        for n in sorted(days.unique()):
            train = frame[days != n].reset_index(drop=True)
            z = marginal(train, rate, cor)
            gains = {k: float(full["log_BF"][k] - z["log_BF"][k]) for k in z["log_BF"]}
            by[str(n)] = dict(
                n_test=int(sum(days == n)),
                log_predictive_relative_constant=gains,
                training_peak_weights=z["within_intermediate"],
            )
            print(
                name,
                n,
                round(gains["intermediate"] - gains["fast"], 3),
                round(gains["intermediate"] - gains["jitter"], 3),
                flush=True,
            )
        result[name] = dict(all_data=full, by_day=by)
    (Z / "pred_nights.json").write_text(
        json.dumps(result, allow_nan=False, indent=2), encoding="utf8", newline="\n"
    )


def companion():
    """Use resolved infrared data and the orbital density limit as separate diagnostics."""
    import requests
    from scipy.interpolate import interp1d

    urls = {
        "BHAC15_iso.ukidss": "https://perso.ens-lyon.fr/isabelle.baraffe/BHAC15dir/BHAC15_iso.ukidss",
        "Table_DA": "https://www.astro.umontreal.ca/~bergeron/CoolingModels/Tables/Table_DA",
    }
    for name, url in urls.items():
        if not (Z / name).exists():
            r = requests.get(url, timeout=90)
            r.raise_for_status()
            (Z / name).write_bytes(r.content)
    assert (
        sha(Z / "BHAC15_iso.ukidss")
        == "e3cd92f709d698c6448a158975558118eb2ae2aec51ae57b57d09bd5a9f2704e"
    )
    assert sha(Z / "Table_DA") == "85017c5d59255aa81d378b7e7ad32b8c3345bc07b3e01a5ced4dadcc97fa342b"
    for k in ["ps1", "uk", "ls"]:
        f = Z / ("meta_" + k + ".csv")
        if f.exists():
            continue
        if k == "ps1":
            r = requests.get(
                "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv",
                params=dict(ra=127.782986, dec=0.225366, radius=15 / 3600),
                timeout=90,
            )
        else:
            table = "ukidss_dr11plus.lassource" if k == "uk" else "ls_dr10.tractor"
            sql = f"select * from {table} where ra between 127.779 and 127.787 and dec between 0.222 and 0.229 limit 100"
            r = requests.get(
                "https://datalab.noirlab.edu/query/query",
                params=dict(sql=sql, ofmt="csv", **{"async": "False"}, profile="default"),
                headers={"X-DL-AuthToken": "anonymous.0.0.anon_access"},
                timeout=90,
            )
        r.raise_for_status()
        f.write_bytes(r.content)

    def at(k, key, id):
        df = pd.read_csv(Z / ("meta_" + k + ".csv"), dtype={key: str})
        match = df[df[key] == id]
        assert len(match) == 1
        return match.iloc[0]

    ps = at("ps1", "objID", "108271277829990890")
    uk = at("uk", "sourceid", "433870468764")
    ls = at("ls", "ls_id", "10995464739488752")
    assert uk.framesetid == 433791772767 and all(uk[c + "pperrbits"] == 0 for c in "yjhk")
    for ra, dec, yr in [
        (ps.raMean, ps.decMean, 2016 + (ps.epochMean - 57388.5) / 365.25),
        (uk.ra, uk.dec, uk.epoch),
        (ls.ra, ls.dec, 2016),
    ]:
        dx = (ra - 127.78298583) * 3600 + 0.00534 * (yr - 2016)
        dy = (dec - 0.22536637) * 3600 + 0.00360 * (yr - 2016)
        assert np.hypot(dx, dy) < 0.3
    mag = np.array([ps[c + "MeanPSFMag"] for c in "grizy"] + [uk[c + "apermag3"] for c in "yjhk"])
    err = np.array(
        [ps[c + "MeanPSFMagErr"] for c in "grizy"] + [uk[c + "apermag3err"] for c in "yjhk"]
    )
    ext = np.array([3.61, 2.59, 1.91, 1.50, 1.25, 1.21, 0.89, 0.56, 0.35])
    atm = np.loadtxt(Z / "Table_DA", skiprows=2)
    atm = atm[atm[:, 1] == 7]
    tracks = {}
    for block in (Z / "BHAC15_iso.ukidss").read_text().split("t (Gyr) =")[1:]:
        age = float(block.splitlines()[0])
        if age in (1.0, 5.0, 10.0):
            rows = [
                line
                for line in block.splitlines()[1:]
                if line.strip() and not line.lstrip().startswith("!")
            ]
            tab = np.loadtxt(rows)
            tracks[age] = interp1d(tab[:, 0], tab, axis=0)
    assert len(tracks) == 3
    cases = []
    for m1, k, p in [
        (0.188, 154.707, 85.67927),
        (0.15, 141.72, 80.85449),
        (0.24, 167.69, 91.11641),
    ]:
        f = k**3 * p * 60 / (2 * np.pi * 1.3271244e11)
        mmin = brentq(lambda m: m**3 / (m + m1) ** 2 - f, 0.01, 0.6)
        masses = np.linspace(mmin, 0.6, 401)
        sep = (1.3271244e11 * (m1 + masses) * (p * 60 / 2 / np.pi) ** 2) ** (1 / 3) / 695700.0
        q = (masses / m1) ** (1 / 3)
        rl = sep * 0.49 * q**2 / (0.6 * q**2 + np.log1p(q))
        geo = []
        for age, fn in tracks.items():
            model = fn(masses)
            ratio = model[:, 4] / rl
            geo.append(
                dict(
                    age=age,
                    radius=model[0, 4],
                    lobe=rl[0],
                    smallest_ratio=ratio.min(),
                    argmin=masses[ratio.argmin()],
                    M_K=model[0, 10],
                )
            )
        cases.append(dict(m1=m1, k=k, period=p, min_mass=mmin, grid=geo))
    # Illustrative irradiation scale for a cool star that fits the low-mass
    # geometry. Two uniform blackbody hemispheres, top-hat photon response.
    wave = np.linspace(400, 900, 501)

    def photons(T):
        return np.trapezoid(wave**-4 / np.expm1(1.43877688e7 / (wave * T)), wave)

    reflection = []
    for m, b, p in [
        (0.15, cases[1]["min_mass"], cases[1]["period"]),
        (
            0.15,
            brentq(
                lambda b: (
                    b**3 / (b + 0.15) ** 2 - 141.72**3 * 85.679271 * 60 / (2 * np.pi * 1.3271244e11)
                ),
                0.01,
                0.6,
            ),
            85.679271,
        ),
        (0.188, cases[0]["min_mass"], cases[0]["period"]),
    ]:
        R1, T1, T2 = 0.078, 15028.0, 2900.0
        R2 = tracks[5.0](b)[4]
        sep = (1.3271244e11 * (m + b) * (p * 60 / (2 * np.pi)) ** 2) ** (1 / 3) / 695700
        for heat in [0.25, 0.5, 0.75, 1.0]:
            day = (T2**4 + heat * 0.5 * T1**4 * (R1 / sep) ** 2) ** 0.25
            contrast = (photons(T1) * R1**2 + photons(day) * R2**2) / (
                photons(T1) * R1**2 + photons(T2) * R2**2
            )
            reflection.append(
                dict(
                    M1=m,
                    M2=b,
                    R1=R1,
                    R2=R2,
                    T1=T1,
                    night=T2,
                    day=day,
                    separation_Rsun=sep,
                    period=p,
                    reprocessed=heat,
                    semi_mmag=1250 * np.log10(contrast),
                )
            )
    tests = []
    # Grid limit is log g=7. Float the color normalization; no mass or radius from this proxy.
    for T in [14197, 15028, 17250]:
        da = interp1d(atm[:, 0], atm[:, [30, 31, 32, 33, 34, 13, 14, 15, 16]], axis=0)(T)
        for dust in [0.0, 0.02, 0.04]:
            shape = da + ext * dust
            offset = np.average((mag - shape)[:5], weights=1 / (err[:5] ** 2 + 0.04**2))
            pred = shape + offset
            for mc in [0.0, cases[0]["min_mass"], cases[1]["min_mass"]]:
                model = pred.copy()
                if mc:
                    cool = (
                        tracks[5.0](mc)[[6, 8, 9, 10]]
                        + 10
                        - 5 * np.log10(0.7781834)
                        + dust * ext[-4:]
                    )
                    model[-4:] = -2.5 * np.log10(10 ** (-0.4 * model[-4:]) + 10 ** (-0.4 * cool))
                tests.append(
                    dict(
                        T=T,
                        EBV=dust,
                        M2=mc,
                        predicted=model.tolist(),
                        chi_opt=np.sum(((mag - model) ** 2 / (err**2 + 0.04**2))[:5]),
                        chi_IR=np.sum(((mag - model) ** 2 / (err**2 + 0.08**2))[5:]),
                    )
                )
    return dict(
        geometry=cases,
        reflection=reflection,
        mag=mag.tolist(),
        err=err.tolist(),
        SED=tests,
        excluded_WISE=[ls.fracflux_w1, ls.fracflux_w2],
        hashes={f: sha(Z / f) for f in [*urls, "meta_uk.csv", "meta_ps1.csv", "meta_ls.csv"]},
    )


def observing_test():
    """Plan new sequences without trusting a phase extrapolation."""
    rng = np.random.default_rng(57183)
    paths = {}
    # 5-minute cadence with 4-minute integrations and a new independent mean each night.
    for ndays in [[0], [0, 1.125], [0, 1.0]]:
        for n in [24, 36, 48]:
            t = np.concatenate([1440 * day + 5 * np.arange(n) for day in ndays])
            X = np.repeat(np.eye(len(ndays)), n, axis=0)

            def template(p):
                ph = 2 * np.pi * t / p
                return np.stack((np.cos(ph), np.sin(ph)), axis=1) * np.sinc(4 / p)

            periods = [85.679271, 80.854491, 91.116410, 62.572122, 19.504002]

            def resid(p):
                q = np.linalg.qr(np.column_stack([X, template(p)]))[0]
                return np.eye(len(t)) - q @ q.T

            matrices = [resid(p) for p in periods]
            for sigma in [20.0, 40.0, 60.0]:
                phase = rng.uniform(0.0, 2 * np.pi, 4096)
                # Reuse identical phase and noise across truths for a paired comparison.
                angles = 155 * np.stack((np.cos(phase), np.sin(phase)), axis=1)
                noise = rng.normal(size=(len(phase), len(t))) * sigma
                results = {}
                for i, truth in enumerate(periods):
                    y = angles @ template(truth).T + noise
                    chis = np.array([np.sum((y @ M) ** 2, axis=1) / sigma**2 for M in matrices])
                    gap = np.min(np.delete(chis, i, axis=0), axis=0) - chis[i]
                    results[str(truth)] = dict(
                        preferred=np.mean(gap > 0),
                        gap12=np.mean(gap >= 12),
                        q10_50_90=np.quantile(gap, [0.1, 0.5, 0.9]).tolist(),
                    )
                paths[f"{int(ndays[-1] * 24)}h_{n}_{int(sigma)}"] = results
    return paths


def extend():
    """Append the secondary evidence without modifying the original orbital fit."""
    r = json.loads((HERE / "evidence.json").read_text(encoding="utf8"))
    out = dict()
    for item, key in [
        ("tess", "TESS"),
        ("extra_lines", "spectroscopy"),
        ("pred_nights", "predictions"),
        ("eclipses", "occultations"),
        ("sedcheck", "companion"),
        ("wider_summary", "repeat_search"),
    ]:
        out[key] = json.loads((Z / (item + ".json")).read_text(encoding="utf8"))
    out["observing_design"] = observing_test()
    out["frozen_commit"] = "1c2aa68981c6ac9465ce7191ef177f3fb7a74322"
    from photometry import science_digest

    expected = {
        "7": "5fbf24b642f02129824a720f0c87654add14c457cfbf1cba87279fd7f9c8561e",
        "34": "e807472a0059ce3304b4ba99b1d5295bc594a403697f904e0f93e96baea3b6a1",
        "61": "bec77c47a2a7cf4a258e470400ed86a1ee9f63657b009ac6745525cbe79f3b39",
        "88": "3593de27d59eb677a9a537036ce4329336ada14762b81a785ba550d8b41251a8",
    }
    assert set(expected) == set(out["TESS"]["sectors"])
    for k, a in out["TESS"]["sectors"].items():
        f = Z / f"tess_{k}.fits"
        with fits.open(f) as hd:
            assert science_digest(hd) == a["science_sha256"] == expected[k], (
                "TESS science payload changed"
            )
        if sha(f) != a["sha"]:
            print("FITS container changed with identical science inputs", k)
    for k, dig in out["companion"]["hashes"].items():
        assert sha(Z / k) == dig
    assert all(len(out["predictions"][k]["by_day"]) == 8 for k in ["base", "skeptical"])
    r["extension"] = out
    output(r)


if __name__ == "__main__":
    import sys

    if len(sys.argv) == 1:
        main()
    if "challenge" in sys.argv:
        challenges()
        predict_nights()
        (Z / "sedcheck.json").write_text(
            json.dumps(companion(), allow_nan=False, indent=2), encoding="utf8", newline="\n"
        )
    if "extend" in sys.argv:
        extend()
