"""Recompute the frozen companion contrasts and their sampling limitations."""

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.stats import binomtest

from motion import (
    astrometry,
    basis,
    indicators,
    mass_function,
    near,
    rv_calibration,
    velocities,
)


def fit_power(t, y, e, p):
    if len(t) < 4:
        return None
    w = e**-2
    r = y - np.average(y, weights=w)
    return float(
        np.square(basis(t, np.array([1 / p]), w) @ r).sum()
        / max(np.average(r**2, weights=w), 1e-15)
    )


def tighter(dif, valid, scale):
    """Retrospective SMD constraint. No indicator enters this optimisation."""
    from scipy.optimize import Bounds, LinearConstraint, milp

    i, j = np.where(valid)
    z = dif[i, j] / scale.to_numpy()
    # A selected edge uses both of its vertices. Bound the signed sums
    # by 0.1 times the number of chosen pairs, separately for each covariate.
    A = np.vstack(
        [np.eye(len(dif))[i].T, np.eye(dif.shape[1])[j].T, z.T - 0.1, -z.T - 0.1]
    )
    limit = np.r_[np.ones(sum(dif.shape[:2])), np.zeros(6)]
    res = milp(
        (dif[i, j] ** 2).sum(axis=1) - 100,
        integrality=1,
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A, -np.inf, limit),
        options={"mip_rel_gap": 0.0},
    )
    assert res.success
    return i[res.x > 0.5], j[res.x > 0.5]


def kepler(t, r, epoch):
    """RV shape from the published astrometric solution, up to the node sign."""
    e = r["eccentricity"]
    omega = np.radians(r["arg_periastron"])
    M = 2 * np.pi * (t - (epoch - 2010) * 365.25 - r["t_periastron"]) / r["period"]
    u = M.copy()
    for _ in range(12):
        u -= (u - e * np.sin(u) - M) / (1 - e * np.cos(u))
    v = np.arctan2(np.sqrt(1 - e * e) * np.sin(u), np.cos(u) - e)
    return np.cos(v + omega) + e * np.cos(omega)


def rv_test(t, y, r, epoch):
    # Independent observable, same mission. Assume light traces the primary.
    k = (
        2
        * np.pi
        * 149597870.7
        / 86400
        * (r["semi_major_axis"] / r["parallax"])
        * np.sin(np.radians(r["inclination"]))
        / (r["period"] * np.sqrt(1 - r["eccentricity"] ** 2))
    )
    out = dict(K_photo=k)
    if len(t) < 10:
        return out
    model = kepler(t, r, epoch)

    def slope(sel):
        x = model[sel] - model[sel].mean()
        return (x @ y[sel]) / (x @ x)

    groups = (t // 182.625).astype(int)
    kfit = slope(np.ones(len(t), bool))
    vals = np.array([slope(groups != g) for g in np.unique(groups)])

    def rms(x):
        return np.std(y - x)

    out.update(
        K_fit=kfit,
        omit_min=vals.min(),
        omit_max=vals.max(),
        n_block=len(vals),
        null_rms=rms(0),
        orbit_rms=min(rms(k * model), rms(-k * model)),
        trend_rms=rms(np.polyval(np.polyfit(t, y, 1), t)),
    )
    return out


def physics(s, a, r):
    # Retrospective plausibility test. Compare the most generous primary lobe
    # at periastron to radii inferred from the published luminosity interval.
    p = r.get("period")
    if not p:
        return {}
    t, y, e = velocities(a["vel"])
    tg, g = np.array(a["g"]).T
    d = dict(
        P=p,
        sP=r["period_error"],
        g_power=fit_power(tg, g, np.ones_like(g), p),
        rv_power=fit_power(t, y, e, p),
        span_P=np.ptp(t) / p if len(t) > 1 else None,
        **astrometry(a["al"], p),
    )
    d["axis_AU"] = (1.5 * (p / 365.25) ** 2) ** (1 / 3)
    if r["solution_type"] == "Orbital":
        d.update(rv_test(t, y, r, a["cat"]["ref_epoch"]))
    if r["solution_type"].startswith("SB1"):
        ecc = r["eccentricity"]
        k = r["semi_amplitude_primary"]
        d.update(mf=mass_function(p, k, ecc), K=k, e=ecc)
        q = np.geomspace(
            0.001, 1e5, 4097
        )  # M1/M2. Vary the unseen mass without a prior.

        def max_lobe(m, e):
            a = 215.032 * (m * (1 + 1 / q) * (p / 365.25) ** 2) ** (1 / 3)
            return np.max(
                a
                * (1 - e)
                * 0.49
                * q ** (2 / 3)
                / (0.6 * q ** (2 / 3) + np.log1p(q ** (1 / 3)))
            )

        d.update(
            R=10 ** (0.5 * s.logL) * (5772 / s.Teff) ** 2,
            Rlo=10 ** (0.5 * s.logL_lo) * (5772 / s.Teff) ** 2,
            lobe=max_lobe(0.9, ecc),
            circular_max=max_lobe(0.9, 0),
        )
    return d


def census(data):
    sample = pd.read_csv(
        "sample.csv", dtype={"dr3": str, "dr4": str, "published_id": str}
    )
    assert dict(sample.sed.value_counts()) == dict(disc=18, shell=29, stellar=22)
    assert sample.dr4.is_unique and set(sample.wd) == set(data["stars"])
    rows = []
    orbits = []
    for s in sample.itertuples(index=False):
        a = data["stars"][s.wd]
        cat = a["cat"]
        assert cat["source_id"] == s.dr4
        nss = [
            (k, r)
            for k, items in data["nss"].items()
            for r in items
            if r["source_id"] == s.dr4
        ]
        # Retain the original outcome separately from the extended census.
        full = [r for k, r in nss if not k.endswith("_supp")]
        main = [r for k, r in nss if k in {
            "nss_two_body_orbit", "nss_acceleration_astro", "nss_non_linear_spectro"
        }]
        extra = [r for k,r in nss if k == "nss_multiple_orbits" or k.endswith("_supp")]
        u = indicators(a)
        for k, r in nss:
            if k == "nss_multiple_orbits":
                # DR4 PulsationSB1: period is the pulsation. Only the second
                # period and its K and eccentricity define the proposed orbit.
                assert r["solution_type"] == "PulsationSB1"
                r = dict(r, solution_type="SB1", period=r["period2"],
                         period_error=r["period2_error"], eccentricity=r["eccentricity2"],
                         semi_amplitude_primary=r["semi_amplitude_primary2"])
            orbits.append(
                dict(
                    wd=s.wd,
                    kind="PulsationSB1 (orbit)" if k == "nss_multiple_orbits" else r["solution_type"],
                    supp=k.endswith("_supp"),
                    **physics(s, a, r),
                )
            )

        def match(r, period=s.benchmark_d):
            return near(r.get("period"), period)

        rows.append(
            dict(
                **(s._asdict() | cat),
                **u,
                **astrometry(a["al"]),
                flag=bool(main),
                full_main=bool(full),
                with_supp=bool(nss),
                added_fit="|".join(r["solution_type"] for r in extra),
                added_orbit_d="|".join(format(r.get("period2") or r["period"], ".6f") for r in extra),
                pulsation_d="|".join(format(r["period"], ".6f") for r in extra if r.get("period2")),
                orbit=any(r.get("period") for r in main),
                sb1=any(r["solution_type"].startswith("SB1") for r in main),
                solution="|".join(r["solution_type"] for r in main),
                periods="|".join(
                    format(r["period"], ".6f") for r in main if r.get("period")
                ),
                published_hit=any(map(match, main)),
                inc_supp=any(match(r) for k, r in nss if k != "nss_multiple_orbits"),
                blind_hit=near(u.get("RV_period"), s.benchmark_d),
                alias=near(u.get("RV_period"), s.benchmark_d, True),
            )
        )
    return pd.DataFrame(rows).set_index("wd"), pd.DataFrame(orbits)


def match(t, label, parallax=False, balanced=False):
    dist = t.pc if not parallax else 1000 / t.parallax.where(t.parallax > 0)
    x = pd.DataFrame(
        dict(d=np.log2(dist), G=t.G4 / 2.5, A=np.log(t.amp + 0.03) / np.log(3))
    ).dropna()
    a = x.loc[x.index.intersection(t.index[t.sed == "disc"])]
    b = x.loc[x.index.intersection(t.index[t.sed == label])]
    scale = ((a.var() + b.var()) / 2) ** 0.5
    dif = a.values[:, None, :] - b.values
    valid = (abs(dif) <= 1).all(axis=2)
    i, j = (
        tighter(dif, valid, scale)
        if balanced
        else linear_sum_assignment(np.where(valid, np.square(dif).sum(axis=2), 1e6))
    )
    keep = valid[i, j]
    aa = a.iloc[i[keep]]
    bb = b.iloc[j[keep]]
    assert len(aa) > 0
    smd = (aa.mean() - bb.mean()) / scale
    A = t.loc[aa.index].reset_index()
    B = t.loc[bb.index].reset_index()
    r = A.flag.astype(int) - B.flag.astype(int)
    win = int((r == 1).sum())
    loss = int((r == -1).sum())
    m = dict(
        pairs=list(zip(aa.index, bb.index, strict=True)),
        n=len(A),
        disc=int(A.flag.sum()),
        control=int(B.flag.sum()),
        win=win,
        loss=loss,
        rd=r.mean(),
        smd=smd.tolist(),
        max_G_gap=float(np.abs(aa.G.to_numpy() - bb.G.to_numpy()).max() * 2.5),
        max_distance_factor=float(2**np.abs(aa.d.to_numpy() - bb.d.to_numpy()).max()),
        p=binomtest(win, win + loss, alternative="greater").pvalue
        if win + loss
        else 1.0,
    )
    m["median_differences"] = {}
    for col in (
        "ruwe",
        "astrometric_excess_noise",
        "ipd_gof_harmonic_amplitude",
        "rv_std_dev",
        "rv_chisq_pvalue",
        "al_mad",
    ):
        v = (A[col] - B[col]).dropna()
        m["median_differences"][col] = [len(v), v.median()]
    # Exact enumeration of the plug-in paired bootstrap, including ties.
    from scipy.stats import multinomial

    count = m["n"]
    prob = [win / count, loss / count, 1 - (win + loss) / count]
    hist = np.zeros(2 * count + 1)
    for i in range(count + 1):
        for j in range(count - i + 1):
            hist[i - j + count] += multinomial.pmf([i, j, count - i - j], count, prob)
    m["paired_bootstrap_95"] = (
        (np.searchsorted(hist.cumsum(), [0.025, 0.975]) - count) / count
    ).tolist()
    return m


def contrasts(t):
    out = {}
    for name, u in [
        ("base", t),
        ("plx", t),
        ("omit117", t.drop("P117")),
        ("balanced", t),
        ("single", t.assign(parallax=t.parallax_single)),
        ("full_main", t.assign(flag=t.full_main)),
        ("with_supp", t.assign(flag=t.with_supp)),
        ("balanced_full_main", t.assign(flag=t.full_main)),
        ("balanced_with_supp", t.assign(flag=t.with_supp)),
    ]:
        m = [
            match(u, label, name in ("plx", "single"), name.startswith("balanced"))
            for label in ["shell", "stellar"]
        ]
        low, high = sorted(m, key=lambda x: x["p"])
        low["holm"] = min(1.0, 2 * low["p"])
        high["holm"] = max(low["holm"], high["p"])
        out[name] = m
    return out


def paired_power(n1, n2, shared, disc, control=0.10):
    """Exact probability both one-sided sign tests pass Holm.

    Assume independent Bernoulli flags per star, counting a disc star in
    both contrasts with the same outcome. Condition on flagged disc counts.
    This measures only the statistical gate, conditional on fixed matching.
    """
    from math import comb
    from scipy.stats import binom

    def pmf(n, k, p):
        return comb(n, k) * p**k * (1-p)**(n-k)

    def tails(n):
        # u = number of disc flags. Only discordant pairs enter the test.
        w, l = np.indices((n+1, n+1))
        p = binom.sf(w-1, w+l, 0.5)
        result = []
        for u in range(n+1):
            a = binom.pmf(w, u, 1-control) * binom.pmf(l, n-u, control)
            result.append([a[p <= alpha].sum() for alpha in (0.025, 0.05)])
        return np.array(result)

    def conditional(n):
        a = tails(n)
        return sum(pmf(n-shared, k, disc) * a[k:k+shared+1]
                   for k in range(n-shared+1))

    a, b = conditional(n1), conditional(n2)
    # Smaller p <= 0.025 and larger <= 0.05. Count the overlap once.
    both = a[:,0]*b[:,1] + a[:,1]*b[:,0] - a[:,0]*b[:,0]
    return float(sum(pmf(shared, i, disc) * v for i, v in enumerate(both)))


def calibrate(data):
    d = {
        k: rv_calibration(a["vel"], int(k[1:]) + 20261226)
        for k, a in data["stars"].items()
    }
    frame = pd.DataFrame.from_dict({k: r for k, r in d.items() if r}, orient="index")
    p = frame.permutation_p.sort_values()
    frame["permutation_holm"] = np.minimum(1, (p * np.arange(len(p), 0, -1)).cummax())
    return frame


# Retrospective, after reading Gaia solutions. Independent BTA PFES and NES spectra.
# Klochkova et al. 2018, Table 2 column 6 (He I + S II + Si II), km/s.
BTA = [
    ("2000-07-08T17:23", -140),
    ("2010-04-06T01:18", -131),
    ("2010-06-01T23:56", -120),
    ("2010-07-30T23:41", -124),
    ("2010-09-24T20:01", -130),
    ("2013-10-12T17:10", -120),
    ("2017-06-08T00:01", -130),
    ("2017-06-13T21:12", -129),
]


def follow_up(data, o):
    # Approximate UTC as TCB here only. Sub-day errors are negligible vs 1767 d.
    r = next(
        x
        for x in data["nss"]["nss_two_body_orbit"]
        if x["source_id"] == data["stars"]["P053"]["cat"]["source_id"]
    )
    t = np.array(
        [
            (np.datetime64(s) - np.datetime64("2010-01-01T00:00"))
            / np.timedelta64(1, "D")
            for s, _ in BTA
        ]
    )
    y = np.array([v for _, v in BTA])
    k = float(o.loc[o.wd == "P053", "K_photo"].item())
    s = pd.read_csv("sample.csv").set_index("wd").loc["P053"]
    radius = 10**(s.logL / 2) * (5772 / s.Teff)**2
    angular = radius / 215.032 * 1000 / s.pc
    out = {"BTA_constant": np.std(y), "V534_radius_Rsun": radius,
           "V534_radius_mas": angular, "V534_axis_radii": r["semi_major_axis"]/angular,
           "V534_flags": [bit for bit in range(63) if int(r["flags"]) & (1 << bit)]}
    for n in [-1, 0, 1]:
        shape = kepler(t, r | dict(period=r["period"] + n * r["period_error"]), 2017.5)
        out[f"BTA_{n}"] = [np.std(y - sign * k * shape) for sign in [-1, 1]]
    multi, = data["nss"]["nss_multiple_orbits"]
    assert multi["source_id"] == data["stars"]["P145"]["cat"]["source_id"]
    for name, p in [("P027", 37.9), ("P152", 22.508), ("P060", 130.0),
                    ("P060", 710.0), ("P145", multi["period"]), ("P145", multi["period2"])]:
        a = data["stars"][name]
        g, y = np.array(a["g"]).T
        t, v, e = velocities(a["vel"])
        out[f"{name}_{p}"] = [
            fit_power(g, y, np.ones(len(y)), p),
            fit_power(t, v, e, p),
        ]
    return out
