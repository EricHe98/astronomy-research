"""Distances, stellar colours and conditional sizes for the eclipse models."""

import hashlib
import io

import numpy as np
import pandas as pd
import requests
from geometry import GM, scale
from location import field
from scipy.optimize import brentq
from timing import CACHE, DEC, RA

MONTREAL = "https://www.astro.umontreal.ca/~bergeron/CoolingModels/Tables/Table_"
DIGEST = {
    "DA": "85017c5d59255aa81d378b7e7ad32b8c3345bc07b3e01a5ced4dadcc97fa342b",
    "DB": "8d4f097f18fe2fd20180b537e8c302df5a27be639b5d47cb5af6282e9f6dabb7",
}


def catalog(table, name, radius=10):
    p = CACHE / (name + ".tsv")
    if not p.is_file():
        args = {"-source": table, "-c": f"{RA} {DEC}", "-c.rs": radius, "-out.all": 1}
        r = requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", params=args, timeout=90)
        r.raise_for_status()
        assert "#Column" in r.text
        p.write_bytes(r.content)
    lines = [
        v
        for v in p.read_text(encoding="utf8", errors="replace").splitlines()
        if v.strip() and not v.startswith("#")
    ]
    return pd.read_csv(io.StringIO("\n".join(lines[:1] + lines[3:])), sep="\t", dtype=str)


def atmos(kind):
    p = CACHE / ("Table_" + kind)
    if not p.is_file():
        r = requests.get(MONTREAL + kind, timeout=120)
        r.raise_for_status()
        p.write_bytes(r.content)
    assert hashlib.sha256(p.read_bytes()).hexdigest() == DIGEST[kind]
    rows = [
        s.split()
        for s in p.read_text().splitlines()
        if len(s.split()) == 50 and s.strip()[0].isdigit()
    ]
    tab = np.array([[float(r[i]) for i in [0, 1, 2, 38, 39, 40, 41, 42]] for r in rows])
    # Interpolate along each gravity sequence before interpolating in
    # mass at fixed temperature. Scattered triangulation of (T,M) can
    # join remote temperatures on the same gently curving mass track.
    grids = [tab[tab[:, 1] == g] for g in np.unique(tab[:, 1])]
    assert all(np.all(np.diff(v[:, 0]) > 0) for v in grids)

    def evaluate(t, m):
        values = np.stack([[np.interp(t, v[:, 0], col) for col in v.T[1:]] for v in grids])
        masses = values[:, 1]
        assert np.all(np.diff(masses) > 0) and masses.min() <= m <= masses.max()
        return np.array([np.interp(m, masses, values[:, i]) for i in [0, 2, 3, 4, 5, 6]])

    for row in tab[(tab[:, 0] >= 8000) & (tab[:, 0] <= 33000) & (tab[:, 1] == 8.0)]:
        np.testing.assert_allclose(evaluate(row[0], row[2]), row[[1, 3, 4, 5, 6, 7]], atol=1.0e-7)
    return evaluate


def roche(q):
    return 0.49 * q ** (2 / 3) / (0.6 * q ** (2 / 3) + np.log1p(q ** (1 / 3)))


def illustrations(distance):
    # Sample distinct primary masses. For each, require that the
    # photometric G-band flux be plausible at the observed parallax.
    # This is a sensitivity calculation, not inference of the donor mass.
    tab = pd.read_csv(CACHE / "geometric.csv")
    seq = tab[
        (tab.limb == 0.35)
        & (tab.floor == 0.03)
        & (tab.omit == -1)
        & ~tab.offset
        & (tab.ratio >= 1.74)
    ].copy()
    seq = seq.sort_values("r2")
    out = []
    target = 18.896046 - 2.5 * np.log10(0.93) - 5 * np.log10(distance / 10)
    for kind in ["DA", "DB"]:
        grid = atmos(kind)
        for mass in [0.55, 0.70, 0.85, 1.0]:
            for A in [0.0, 0.14]:
                temp = brentq(lambda t: grid(t, mass)[1] - (target - A), 8000, 35000)
                logg, mg, bp, rp, fuv, nuv = grid(temp, mass)
                radius = np.sqrt(GM * mass / (10**logg * 1.0e-5))

                # With a Roche-filling occultor, use an equivalent-volume
                # sphere, not a claim that its silhouette is exactly round.
                def diff(q):
                    return radius / scale(mass * (1 + q)) - np.interp(roche(q), seq.r2, seq.r1)

                low, high = [
                    brentq(lambda q: roche(q) - size, 1.0e-5, 1.0)
                    for size in [seq.r2.min(), seq.r2.max()]
                ]
                if diff(low) * diff(high) > 0:
                    continue
                q = brentq(diff, low, high)
                a = scale(mass * (1 + q))
                r = roche(q) * a
                angle = np.interp(roche(q), seq.r2, seq.inc)
                rho = 3 * mass * q * 1.98841e33 / (4 * np.pi * (r * 1.0e5) ** 3)
                out.append(
                    dict(
                        grid=kind,
                        m1=mass,
                        AG=A,
                        T=temp,
                        BP_RP=bp - rp,
                        FUV_NUV=fuv - nuv,
                        r1=radius,
                        q=q,
                        m2=mass * q,
                        r2=r,
                        i=angle,
                        a=a,
                        rho=rho,
                    )
                )
    d = pd.DataFrame(out)
    d.to_csv(CACHE / "sizes.csv", index=False)
    print(d.round(4).to_string(index=False))


if __name__ == "__main__":
    v = catalog("B/vsx/vsx", "vsx_new", 20)
    print(v[["OID", "Name", "Type", "Period", "Epoch"]])
    b = catalog("J/MNRAS/508/3877/maincat", "warwick")
    print(b[["WDJname", "TeffH", "MassH", "TeffHe", "MassHe"]])
    g = catalog("II/335/galex_ais", "galex")
    print(g[["Name", "FUVmag", "NUVmag", "Fafl", "Nafl", "E(B-V)"]])
    f = field().iloc[0]
    u = f.parallax + np.array([0.0, 0.046, 0.092]) + np.array([-1, 0, 1]) * f.parallax_error
    dist = 1000 / u
    print("pc, ly, absolute G", dist, dist * 3.26156, f.phot_g_mean_mag - 5 * np.log10(dist / 10))
    illustrations(dist[1])
