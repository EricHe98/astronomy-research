"""Photons are used once. Compare floating-zero circular hypotheses with exposure integration."""

import numpy as np, pandas as pd
from scipy.optimize import minimize_scalar
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers
from census import C

iers.conf.auto_download = False
APO = EarthLocation.from_geodetic(-105.8203, 32.7803, 2788)


def prepare():
    t = pd.read_csv(C / "targets.csv")
    d = pd.read_csv(C / "desi.csv")
    q = d.query(
        "0<RV_B_error<100 and 0<RV_R_error<100 and abs(RV_B)<750 and abs(RV_R)<750"
    ).copy()
    wb = q.RV_B_error**-2
    wr = q.RV_R_error**-2
    q["v"] = (q.RV_B * wb + q.RV_R * wr) / (wb + wr)
    q["err"] = np.maximum((wb + wr) ** -0.5, abs(q.RV_B - q.RV_R) * 0.5)
    q["site"] = "D"
    q["time"] = q.BMJD + 69.184 / 86400
    q["s"] = q.EXPTIME
    z = pd.read_csv(C / "sloan.csv")
    w = pd.read_csv(C / "v20.csv")
    assert set(w.site) <= set(["APO", "LCO"])
    w["station"] = w.site
    w["site"] = "S"
    z["site"] = "V"
    z["v"] = z.RV
    z["err"] = z.eRV
    z["t"] = z.TAI
    z["s"] = 900.0
    # The legacy VAC supplies midpoint TAI seconds. Duration approximate for legacy-only points.
    z = z[
        ~z.apply(
            lambda r: bool(((w.id.eq(int(r.id))) & ((w.t - r.t).abs() < 5)).any()),
            axis=1,
        )
    ]
    s = pd.concat([w[w.good], z], ignore_index=True).merge(
        t[["id", "ra", "dec"]], on="id"
    )
    assert not s.duplicated(["id", "t"]).any()
    is_lco = s.station.eq("LCO")
    tt = Time(
        s.t.to_numpy() / 86400,
        format="mjd",
        scale="tai",
        location=EarthLocation.from_geodetic(
            np.where(is_lco, -70.692, -105.8203),
            np.where(is_lco, -29.015, 32.7803),
            np.where(is_lco, 2380, 2788),
        ),
    )
    s["time"] = (tt.tdb + tt.light_travel_time(SkyCoord(s.ra, s.dec, unit="deg"))).mjd
    out = pd.concat([s, q], ignore_index=True)[["id", "time", "site", "s", "v", "err"]]
    out = (
        out.query("err>0 and err<100 and abs(v)<750")
        .sort_values(["id", "time"])
        .merge(t[["id", "name"]], on="id")
    )
    out.to_csv(C / "rv.csv", index=False)
    return out


def evaluate(t, s, v, w, g, f):
    # weighted projections; centre each instrument separately
    f = np.atleast_1d(f)
    a = np.multiply.outer(f, 2 * np.pi * t)
    h = np.sinc(np.multiply.outer(f, s))
    u = np.sin(a) * h
    c = np.cos(a) * h
    for i in g:
        if not len(i):
            continue
        weights = w[i] / w[i].sum()
        u[:, i] -= (u[:, i] @ weights)[:, None]
        c[:, i] -= (c[:, i] @ weights)[:, None]
    xx = u * u @ w
    yy = c * c @ w
    xy = u * c @ w
    xv = u @ (v * w)
    yv = c @ (v * w)
    det = np.maximum(xx * yy - xy * xy, 1e-30)
    A = (xv * yy - yv * xy) / det
    B = (yv * xx - xv * xy) / det
    return A * xv + B * yv, np.hypot(A, B)


def distinct(ranked, period, baseline):
    """Collapse numerical copies, keeping nearby independent cycle counts."""
    out = []
    for r in ranked:
        if all(abs(1440 / period(r) - 1440 / period(q)) * baseline > 1e-4 for q in out):
            out.append(r)
    return out


def fit(d, os=8, lo=0.5, hi=80, noise=15, top=8):
    d = d.copy()
    t = d.time.values
    t = t - t[0]
    s = d.s.values / 86400
    w = 1 / (d.err.values**2 + noise**2)
    v = d.v.to_numpy().copy()
    g = [np.where((d.site == "D").values == val)[0] for val in (True, False)]
    for i in g:
        if len(i):
            v[i] -= np.average(v[i], weights=w[i])
    null = (w * v * v).sum()

    def calc(f):
        return evaluate(t, s, v, w, g, f)

    step = 1 / (os * max(0.5, t.ptp() if hasattr(t, "ptp") else np.ptp(t)))
    freq = np.arange(lo, hi, step)
    scores = np.concatenate(
        [calc(freq[i : i + 12000])[0] for i in range(0, len(freq), 12000)]
    )
    k = np.flatnonzero(
        (scores >= np.r_[-np.inf, scores[:-1]]) & (scores >= np.r_[scores[1:], -np.inf])
    )
    arr = []
    for idx in k[np.argsort(-scores[k])[: max(32, top * 2)]]:
        f = freq[idx]
        delta = minimize_scalar(
            lambda df: -calc([f + df])[0][0],
            method="bounded",
            bounds=(max(lo - f, -step), min(step, hi - f)),
            options={"xatol": step * 1e-6},
        ).x
        gain, K = calc([f + delta])
        arr.append((1440 / (f + delta), null - gain[0], K[0]))
    return null, distinct(sorted(arr, key=lambda u: u[1]), lambda q: q[0], np.ptp(t))[:top]


def search(rv, ids, output):
    rows = []
    for i in ids:
        d = rv[rv.id == i]
        if len(d) < 5:
            continue
        null, peaks = fit(d)
        out = dict(
            id=i,
            name=d.name.iloc[0],
            n=len(d),
            days=len(set(np.floor(d.time))),
            desi_used=(d.site == "D").sum(),
            null=null,
            p=peaks[0][0],
            chi=peaks[0][1],
            k=peaks[0][2],
            gain=null - peaks[0][1],
            gap=(peaks[1][1] - peaks[0][1]) if len(peaks) > 1 else 0,
            p2=peaks[1][0] if len(peaks) > 1 else 0,
        )
        rows.append(out)
        pd.DataFrame(rows).to_csv(C / output, index=False)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    rv = prepare()
    names = ["J0831+0013", "J0857+0342", "J0736+1622", "J1337+3952"]
    print(
        search(rv, rv[rv.name.isin(names)].id.unique(), "bench.csv")
        .round(2)
        .to_string(index=False)
    )
