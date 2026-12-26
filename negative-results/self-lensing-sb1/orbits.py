"""Freeze Gaia inputs and compute conjunctions before using any TESS flux."""

import gzip
import hashlib
import io
import os
import time
import zipfile
from pathlib import Path
from urllib.parse import urljoin

import numpy as np
import pandas as pd
import requests
from astropy.time import Time

HERE = Path(__file__).resolve().parent
P = Path(os.environ.get("SLB_CACHE", HERE.parents[1] / "data/cache/self-lensing-sb1"))
P.mkdir(exist_ok=True, parents=True)
TAP = "https://gea.esac.esa.int/tap-server/tap/"
SL5, SL6 = 5213080743808714112, 4763604543604790272
TIC = {SL5: 272090787, SL6: 382044802}
REF = Time(2017.5, format="jyear", scale="tcb")
T0 = REF.tdb.jd - 2457000
RATE = 1 - 1.550519768e-8
GM = 1.3271244e11
RSUN = 695700.0
C = 299792.458


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def tap(name, ids=None, cache=None, condition=None):
    path = P / ((cache or name) + ".csv")
    if not path.exists():
        sql = (
            (HERE / "sample.adql").read_text().split("-- " + name + "\n")[1].split("-- ")[0].strip()
        )
        if condition is not None:
            sql = sql.split("AND ((g.phot_g_mean_mag<13")[0] + "AND " + condition
        if ids is not None:
            sql = sql.replace("{ids}", ",".join(map(str, ids)))
        r = requests.post(
            TAP + "async",
            data=dict(
                REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=sql, PHASE="RUN", MAXREC=2000000
            ),
            allow_redirects=False,
            timeout=55,
        )
        r.raise_for_status()
        job = urljoin(TAP, r.headers["Location"])
        path.with_suffix(".csv.job").write_text(job)
        for _ in range(360):
            time.sleep(5)
            res = requests.get(job + "/phase", timeout=45)
            res.raise_for_status()
            if res.text.strip() == "COMPLETED":
                break
            if res.text.strip() in {"ERROR", "ABORTED"}:
                raise RuntimeError(requests.get(job + "/error", timeout=45).text[:1200])
        else:
            raise TimeoutError(job)
        r = requests.get(job + "/results/result", timeout=240)
        r.raise_for_status()
        assert r.content.startswith(b"source_id,") and r.content.count(b"\n") < 2000000
        path.write_bytes(r.content)
    return pd.read_csv(path, dtype={"source_id": "int64"})


def velocities(sid):
    path = P / f"rv{sid}.csv"
    if not path.exists():
        r = requests.post(
            "https://gea.esac.esa.int/data-server/data",
            data=dict(
                RETRIEVAL_TYPE="EPOCH_PARAMETERS_RVS_SINGLE",
                ID=str(sid),
                RELEASE="Gaia DR4",
                FORMAT="csv",
                DATA_STRUCTURE="DATAMODEL_GAIA",
                VALID_DATA="false",
            ),
            timeout=240,
        )
        r.raise_for_status()
        raw = r.content
        if raw.startswith(b"PK"):
            with zipfile.ZipFile(io.BytesIO(raw)) as z:
                (filename,) = z.namelist()
                raw = z.read(filename)
        if raw.startswith(b"\x1f\x8b"):
            raw = gzip.decompress(raw)
        path.write_bytes(raw)
    df = pd.read_csv(path)
    assert (df.source_id == sid).all() and len(df) > 0
    return df


def parent(name="primary"):
    if name == "secondary":
        # The combined OR exceeded ESA's anonymous 60 s execution limit.
        # Evaluate its disjoint magnitude/period clauses without changing any cut.
        conditions = [
            "g.phot_g_mean_mag<13 AND n.period>=10 AND n.period<20",
            "g.phot_g_mean_mag>=13 AND g.phot_g_mean_mag<14 AND n.period BETWEEN 10 AND 400",
        ]
        short = tap(name, cache="secondary_0", condition=conditions[0])
        width = 1 << 60

        def chunk(j):
            lo, hi = j * width, (j + 1) * width
            cut = conditions[1] + f" AND n.source_id>={lo} AND n.source_id<{hi}"
            return tap(name, cache=f"secondary_faint_{j}", condition=cut)

        from concurrent.futures import ThreadPoolExecutor

        with ThreadPoolExecutor(2) as pool:
            d = pd.concat([short, *pool.map(chunk, range(6))], ignore_index=True)
    else:
        d = tap(name)
    assert (d.solution_type == "SB1").all() and (d.ref_epoch == 2017.5).all()
    assert (d.eccentricity.notna() | (d.subtype == "Circular")).all()
    d.loc[d.subtype == "Circular", "eccentricity"] = 0.0
    d["fm"] = (
        d.period
        * 86400
        * d.semi_amplitude_primary**3
        * (1 - d.eccentricity**2) ** 1.5
        / (2 * np.pi * GM)
    )
    d["MG"] = d.phot_g_mean_mag - 10 + 5 * np.log10(d.parallax)
    d["dwarf"] = np.where(d.logg.notna(), d.logg >= 3.5, d.MG > 2)
    d = d[
        (d.fm >= np.where(d.period < 20, 0.04, 0.02))
        & (d.fm <= 0.15)
        & ((d.phot_g_mean_mag < 13) | d.dwarf)
    ].copy()
    assert not d.source_id.duplicated().any()
    assert not d.source_id.isin(TIC).any()
    return d.sort_values(["dwarf", "source_id"], ascending=[False, True])


def anomaly(nu, e):
    E = np.arctan2(np.sqrt(1 - e * e) * np.sin(nu), e + np.cos(nu))
    return E - e * np.sin(E)


def sb1(row):
    """Mean vector and covariance of (BTJD of central conjunction, TDB period).
    Unwrap the mean anomaly about the fitted phase before differentiating."""
    assert row.solution_type == "SB1" and row.bit_index in [121, 127]
    c = np.fromstring(row.correlations.strip("()[]"), sep=",")
    assert len(c) == 15
    corr = np.eye(6)
    idx = np.tril_indices(6, -1)
    corr[idx] = c
    corr += np.tril(corr, -1).T
    errors = np.array(
        [
            row.center_of_mass_velocity_error,
            row.period_error,
            row.semi_amplitude_primary_error,
            row.eccentricity_error,
            row.arg_periastron_error,
            row.t_periastron_error,
        ]
    )
    circular = row.subtype == "Circular"
    e, w = (0.0, 0.0) if circular else (row.eccentricity, np.deg2rad(row.arg_periastron))
    p = row.period
    nu = np.pi / 2 - w
    F = anomaly(nu, e) / (2 * np.pi)
    # dM/d(e,nu) at fixed true anomaly and eccentricity respectively.
    de = -np.sqrt(1 - e**2) * np.sin(nu) * (2 + e * np.cos(nu)) / (1 + e * np.cos(nu)) ** 2
    dw = -((1 - e**2) ** 1.5) / (1 + e * np.cos(nu)) ** 2 * np.pi / 180
    jac = np.array([[0, F, 0, p * de / (2 * np.pi), p * dw / (2 * np.pi), 1], [0, 1, 0, 0, 0, 0]])
    active = [1, 5] if circular else [1, 3, 4, 5]
    A = jac[:, active] * errors[active] * RATE
    cov = A @ corr[np.ix_(active, active)] @ A.T
    if not np.isfinite(cov).all() or np.linalg.eigvalsh(cov)[0] <= 0:
        raise ValueError("invalid timing covariance")
    return dict(
        tc=T0 + RATE * (row.t_periastron + F * p),
        period=p * RATE,
        cov=cov.tolist(),
        e=e,
        omega=w,
        K=row.semi_amplitude_primary,
        secondary=((anomaly(nu + np.pi, e) / (2 * np.pi) - F) % 1) * p * RATE,
    )


def star(r, o):
    """A transparent photometric proxy for grid spacing, not a mass determination."""
    mg = r.phot_g_mean_mag - 10 + 5 * np.log10(r.parallax)
    lum = 10 ** (0.4 * (4.67 - mg))
    teff = np.clip(r.teff, 3000, 11000) if np.isfinite(r.teff) else 5772.0
    R = np.clip(np.sqrt(lum) * (5772 / teff) ** 2, 0.25, 30.0)
    m = np.clip(lum**0.25, 0.5, 2.5)
    p, e, w, k = o["period"], o["e"], o["omega"], o["K"]
    f = p / RATE * 86400 * k**3 * (1 - e**2) ** 1.5 / (2 * np.pi * GM)
    lo, hi = 0.0, 20.0
    for _ in range(42):
        q = (lo + hi) / 2
        if q**3 / (m + q) ** 2 > f:
            hi = q
        else:
            lo = q
    a = (GM * (m + q) * (p * 86400 / (2 * np.pi)) ** 2) ** (1 / 3) / RSUN
    sep = a * (1 - e**2) / (1 + e * np.sin(w))
    duration = p * R / (np.pi * a) * np.sqrt(1 - e**2) / (1 + e * np.sin(w))
    re2 = 4 * GM * q * sep / (C**2 * RSUN)
    rw = 0.0112 * np.sqrt((1.44 / q) ** (2 / 3) - (q / 1.44) ** (2 / 3)) if q < 1.44 else np.nan
    return dict(
        mass=m,
        radius=R,
        fm=f,
        m2=q,
        duration=duration,
        ppt=1000 * (2 * re2 - rw**2) / R**2,
        transit_prob=min(1.0, R / sep),
    )


def rvmodel(t, x):
    tc, p, k, g, h, l = x
    e = np.hypot(h, l)
    w = np.arctan2(l, h)
    M = anomaly(np.pi / 2 - w, e) + 2 * np.pi * (t - tc) / p
    E = M.copy()
    for _ in range(10):
        E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    nu = np.arctan2(np.sqrt(1 - e**2) * np.sin(E), np.cos(E) - e)
    return g + k * (np.cos(nu + w) + h)


def rvfit(sid):
    """No catalogue period, velocity, orientation or epoch supplied."""
    from astropy.timeseries import LombScargle
    from scipy.optimize import least_squares
    from scipy.signal import find_peaks

    a = velocities(sid)
    d = a[a.rv_validity_flag & (a.radial_velocity_error > 0) & np.isfinite(a.radial_velocity)]
    assert d.transit_id.is_unique
    t = Time(d.obs_time_rv.to_numpy() + 2455197.5, format="jd", scale="tcb").tdb.jd - 2457000
    y = d.radial_velocity.to_numpy()
    s = np.hypot(d.radial_velocity_error.to_numpy(), 0.3)
    mid = np.mean(t)
    f = np.arange(1 / 400, 1 / 10, 1 / (np.ptp(t) * 30))
    power = LombScargle(t, y, s).power(f)
    peaks = find_peaks(power)[0]
    solutions = []
    for j in peaks[np.argsort(power[peaks])[-20:]]:
        p = 1 / f[j]
        phi = 2 * np.pi * (t - mid) / p
        A = np.column_stack([np.ones(len(t)), np.cos(phi), np.sin(phi)])
        g, b, c = np.linalg.lstsq(A / s[:, None], y / s, rcond=None)[0]
        tc = mid + np.arctan2(b, -c) * p / (2 * np.pi)
        x = [tc, p, np.hypot(b, c), g, 0.0, 0.0]
        span = 0.55 * p**2 / np.ptp(t)
        bounds = (
            [tc - p / 2, max(10, p - span), 0, -1000, -0.55, -0.55],
            [tc + p / 2, min(400, p + span), 1000, 1000, 0.55, 0.55],
        )
        fit = least_squares(
            lambda z: (rvmodel(t, z) - y) / s, x, bounds=bounds, x_scale="jac", max_nfev=400
        )
        if fit.success:
            solutions.append(fit)
    solutions.sort(key=lambda fit: fit.cost)
    fit = solutions[0]
    tc, p, k, g, h, l = fit.x
    cov = np.linalg.inv(fit.jac.T @ fit.jac) * max(1, 2 * fit.cost / (len(t) - 6))
    e, w = np.hypot(h, l), np.arctan2(l, h)
    sec = ((anomaly(3 * np.pi / 2 - w, e) - anomaly(np.pi / 2 - w, e)) / (2 * np.pi) % 1) * p
    return dict(
        tc=tc,
        period=p,
        cov=cov[:2, :2].tolist(),
        e=e,
        omega=w,
        K=k,
        secondary=sec,
        gamma=g,
        h=h,
        l=l,
        n=len(t),
        chi2=2 * fit.cost,
        rv_aliases=[[z.x[1], 2 * z.cost] for z in solutions],
        raw_sha=digest(P / f"rv{sid}.csv"),
    )


def select(row, orbit=None):
    o = sb1(row) if orbit is None else orbit
    return dict(
        id=int(row.source_id), ra=row.ra, dec=row.dec, G=row.phot_g_mean_mag, **o, **star(row, o)
    )


def timing(o, n):
    return np.sqrt(o["cov"][0][0] + 2 * n * o["cov"][0][1] + n * n * o["cov"][1][1])


def benchmarks():
    d = tap("controls")
    (c5,) = d[(d.source_id == SL5) & (d.solution_type == "SB1")].itertuples()
    # Only source-level stellar parameters of SL6 enter the duration model.
    assert not ((d.source_id == SL6) & (d.solution_type == "SB1")).any()
    (c6,) = d[d.source_id == SL6][
        ["source_id", "ra", "dec", "phot_g_mean_mag", "parallax", "teff"]
    ].itertuples()
    return {SL5: select(c5), SL6: select(c6, rvfit(SL6))}


def timing_check(name):
    """Cross-check the local derivatives with a half-angle calculation and the RV sign with Kepler's equation."""

    a = parent(name)
    print(name, a.subtype.value_counts().to_dict())
    r = a.loc[a.subtype != "Circular"]
    e = r.eccentricity.values
    w = np.deg2rad(r.arg_periastron.values)
    nu = np.pi / 2 - w
    eps = 1.0e-5

    def M(n, e):
        E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(n / 2), np.sqrt(1 + e) * np.cos(n / 2))
        return E - e * np.sin(E)

    def diff(x, y):
        return np.angle(np.exp(1j * (x - y))) / (2 * eps)

    de = diff(M(nu, e + eps), M(nu, e - eps))
    dw = diff(M(nu - eps, e), M(nu + eps, e))
    jac0 = -np.sqrt(1 - e**2) * np.sin(nu) * (2 + e * np.cos(nu)) / (1 + e * np.cos(nu)) ** 2
    jac1 = -((1 - e**2) ** 1.5) / (1 + e * np.cos(nu)) ** 2
    print("max derivative errors", np.abs(jac0 - de).max(), np.abs(jac1 - dw).max())
    assert np.allclose(jac0, de, atol=2e-8, rtol=1e-8) and np.allclose(
        jac1, dw, atol=2e-8, rtol=1e-8
    )
    for row in a.itertuples():
        o = sb1(row)
        t = o["tc"] + o["period"] * np.array([-0.0001, 0, 0.0001])
        h, l = o["e"] * np.cos(o["omega"]), o["e"] * np.sin(o["omega"])
        y = rvmodel(t, [o["tc"], o["period"], o["K"], 0, h, l]) - o["K"] * h
        assert y[0] > 0 and y[2] < 0 and abs(y[1]) < 1.0e-7
    print("red to blue", len(a))


if __name__ == "__main__":
    import sys

    timing_check("secondary" if "--secondary" in sys.argv else "primary")
