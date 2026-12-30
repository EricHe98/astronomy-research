"""28 Cyg primary velocities. CDS J/A+A/699/A321, tables 3 and 4."""

import io
from orbit import ROOT, clean, ls
import numpy as np
import pandas as pd


def parse(raw):
    txt = "\n".join(x for x in raw.splitlines() if x and x[0].isdigit())
    return pd.read_csv(
        io.StringIO(txt),
        sep="\t",
        names=["hjd", "absorption", "wings", "inst"],
        skipinitialspace=True,
    )


def write(tables):
    d = pd.concat([parse(z) for z in tables], ignore_index=True)
    # Historical electronic columns are sparse. Retain the absorption-only rows.
    d.sort_values("hjd").to_csv(
        ROOT / "rv.csv", float_format="%.4f", lineterminator="\n", index=False
    )


def fetch():
    from obtain import download, C

    tables = []
    for num in (3, 4):
        p = download(
            C / f"rv{num}.tsv",
            "https://vizier.idia.ac.za/viz-bin/asu-tsv",
            {
                "-source": f"J/A+A/699/A321/table{num}",
                "-out.max": "unlimited",
                "-out.all": "",
            },
            b"HJD",
        )
        tables.append(p.read_text(encoding="utf8"))
    write(tables)


def component(t, period=359.26, T=59524.8):
    return -np.sin(2 * np.pi * (t - T) / period)


def prepare(d, kind="wings", subset="ccd", night=False):
    keep = (
        (d.inst <= 6)
        if subset == "ccd"
        else (d.inst > 6) if subset == "plates" else np.ones(len(d), dtype=bool)
    )
    a = (
        d.loc[keep & d[kind].notna(), ["hjd", kind, "inst"]]
        .rename(columns={kind: "v"})
        .copy()
    )
    a["night"] = np.floor(a.hjd)
    if night:
        a = a.groupby(["inst", "night"], as_index=False).mean()
    a["season"] = np.floor((a.hjd - 51544.5) / 365.25)
    return a


def measure(a, offsets=False, period=359.26, T=59524.8, details=False):
    # A free constant for each instrument or for each photographic/electronic era.
    t = a.hjd.to_numpy()
    groups = a.inst if offsets else (a.inst > 6)
    N = pd.get_dummies(groups, dtype=float).values
    err = np.where(a.inst > 6, 15.75, 2.97)
    x = component(t, period, T)
    w = 1 / err
    X = N * w[:, None]
    y = a.v.to_numpy() * w
    v = clean(X, x * w)
    r = clean(X, y)
    K = v @ r / (v @ v)
    res = r - v * K
    if details:
        return x, r / w, v / w, res / w, err
    out = dict(
        n=len(a),
        seasons=a.season.nunique(),
        k=K,
        formal=1 / np.linalg.norm(v),
        rms=np.mean((res / w) ** 2) ** 0.5,
        improvement=(v @ r) ** 2 / (v @ v),
        chi=res @ res,
    )
    for tag in ["season", "night"]:
        k = []
        for val in a[tag].unique():
            j = (a[tag] != val).to_numpy()
            f = clean(X[j], (x * w)[j])
            if f @ f > 1e-8:
                k.append(f @ clean(X[j], y[j]) / (f @ f))
        out[tag] = np.std(k) * np.sqrt(len(k) - 1)
        out[tag + "_lo"] = min(k)
        out[tag + "_hi"] = max(k)
    return out


OMIT = [
    22846.720,
    23620.747,
    23736.623,
    24373.701,
    24379.778,
    24385.710,
    24386.700,
    24679.788,
    24697.723,
    24701.809,
    25522.584,
    25525.621,
]


def orbit_compare(a):
    """Predict one season at a time at fixed phase and for the freest yearly alias."""
    t = a.hjd.to_numpy()
    y = a.v.to_numpy()
    x = component(t)
    V = a.season.to_numpy()
    Z = pd.get_dummies(a.inst, dtype=float).values
    c = {"constant": Z, "orbit": np.c_[Z, x]}
    for name, p in [("year", 365.25), ("free", 359.26)]:
        h = 2 * np.pi * (t - 59524.8) / p
        c[name] = np.c_[Z, -np.sin(h), np.cos(h)]
    c["both"] = np.c_[c["year"], x]
    out = []
    for name, M in c.items():
        b = ls(M, y)
        e = y - M @ b
        resid = []
        for q in np.unique(V):
            k = q != V
            # Skip points on spectrographs absent outside the deleted season.
            j = (~k) & np.isin(a.inst.values, np.unique(a.inst.values[k]))
            resid.extend(y[j] - M[j] @ ls(M[k], y[k]))
        out.append(
            (
                name,
                len(resid),
                np.sqrt(np.mean(np.square(resid))),
                np.linalg.norm(e) ** 2 / 2.97**2,
                b[-1],
            )
        )
    return out


def published_rows(d):
    omit = np.min(abs(d.hjd.values[:, None] - OMIT), axis=1) < 0.0001
    return d.loc[(d.hjd >= 20000) & ~omit].copy()


def weights():
    # Equal weight reproduces Table 8 at its fixed elements. No tuning of the clock.
    d = published_rows(pd.read_csv(ROOT / "rv.csv"))
    a = prepare(d, "wings", "all")
    old = (a.inst > 6).to_numpy()
    x = component(a.hjd.to_numpy())
    M = np.c_[(~old).astype(float), old.astype(float), x]
    y = a.v.to_numpy()
    full = ls(M, y)
    r = y - M @ full
    leave = np.array(
        [ls(M[a.season != s], y[a.season != s])[-1] for s in a.season.unique()]
    )
    return (
        len(a),
        full,
        np.array([np.mean(r[~old] ** 2) ** 0.5, np.mean(r[old] ** 2) ** 0.5]),
        np.std(leave) * np.sqrt(len(leave) - 1),
        measure(a)["k"],
        measure(prepare(d, "wings", "all", True), True)["k"],
    )


def ultraviolet():
    # Wang et al. 2018 Table 3, HD 191610, HJD-2400000 and SWP cross-correlation
    # peak speeds. These velocities entered both earlier orbit solutions.
    days, speed, sigma = np.array(UV).T
    X = np.c_[np.ones(len(days)), -component(days)]
    return np.array(
        [
            ls(X[j:] / w[j:, None], speed[j:] / w[j:])
            for w in (np.ones(len(days)), sigma)
            for j in [0, 1]
        ]
    )


UV = [
    [46245.3612, -16.5, 2.4],
    [46337.6586, 10.5, 8.9],
    [46337.683, 17.6, 10.8],
    [46337.7275, 17.7, 7.1],
    [46337.7501, 11.1, 8.9],
    [46337.848, 16.0, 9.7],
    [46337.8987, 16.2, 15.3],
    [46338.7622, 19.8, 6.5],
    [46338.7881, 18.4, 5.8],
    [46338.8322, 17.1, 9.3],
    [46338.8545, 11.4, 13.3],
    [46338.8767, 26.0, 7.5],
    [46692.0815, 8.2, 5.5],
    [47790.2654, 10.7, 16.9],
    [47790.3374, 8.5, 4.7],
    [47791.2331, 15.9, 10.6],
    [47791.3635, 21.3, 16.4],
    [47791.427, 3.5, 11.8],
    [47791.5566, 14.5, 5.8],
    [47791.6179, 8.0, 13.4],
    [47791.7448, 3.3, 12.1],
    [47791.808, 12.4, 14.7],
    [47792.0716, 8.4, 16.5],
    [47792.2865, 18.2, 6.5],
    [47792.437, 6.7, 5.9],
]
