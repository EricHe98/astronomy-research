"""Orbit injections in real Gaia and Hipparcos RR Lyrae fields."""

import numpy as np
import pandas as pd
from sky import ROOT, REF, YEAR, read, scan, phi, plate, noise
from motion import Orbit, functions, apparent, parvector, L2, BROWN, sini

HIP_EPOCH = 48348.5625


def straight(d, floor=0.25):
    a = plate(d)
    w = noise(d, floor)
    return np.linalg.lstsq(a / w[:, None], d.al.to_numpy() / w, rcond=None)[0]


def pos(b, epoch=HIP_EPOCH):
    return b[:2] + (epoch - REF) / YEAR * b[2:4]


def diff(orb, fit, epoch=HIP_EPOCH):
    loss, i, node, b, r = fit
    return pos(b - orb.zero[1], epoch) + b[4] * apparent([epoch], orb.orbit, i, node)[0]


def null(d):
    b = straight(d)
    # Set only the five nuisance terms, preserving real residuals,
    # scan law, source variability, binaries and other systematics.
    return d.assign(al=d.al.values - plate(d) @ b + 1.592 * d.par.values)


def add(d, m, node, direct):
    i = np.arcsin(sini(m))
    if not direct:
        i = np.pi - i
    dy = 1.592 * parvector(d, L2, i, node)
    injected = d.assign(al=d.al.values + dy)
    true = np.array([*diff_kepler(d, dy, i, node), i])
    return injected, true


def diff_kepler(d, dy, i, node):
    linear = straight(d.assign(al=dy))
    return 1.592 * apparent([HIP_EPOCH], L2, i, node)[0] - pos(linear)


def check(d, hemi=0):
    a = Orbit(d)
    fit = a.fit(hemi=hemi)
    gain = a.zero[0] - fit[0]
    values = a.describe(fit)
    return gain, values[5], diff(a, fit), fit[1], values[-1]


def trials():
    rows = []
    # Quasi-uniform nodes with different phases in the two directions.
    for j, (sid, d) in enumerate(read("controls").groupby("source_id")):
        star = null(d)
        if len(d) < 15 or d.mjd.max() - d.mjd.min() < 1278:
            rows.append(dict(source_id=sid, n=len(d), used=False))
            continue
        gain, m, vec, ang, rms = check(star)
        row = dict(source_id=sid, n=len(d), used=True, null=gain, rms=rms)
        for label, mass in [("low", 0.55), ("high", 1.98)]:
            alt, truth = add(star, mass, (j * 0.61803399 % 1) * np.pi * 2, j % 2 == 0)
            g, val, v, i, r = check(alt)
            sign = 1 if j % 2 == 0 else -1
            if np.cos(i) * sign > 0:
                own = v
            else:
                own = check(alt, sign)[2]
            row[label + "_same"] = np.linalg.norm(own - truth[:2])
            row[label + "_flip"] = int(np.cos(i) * sign < 0)
            row[label] = g
            row[label + "_mass"] = val
            row[label + "_error"] = np.linalg.norm(v - truth[:2])
            row[label + "_inclination"] = np.rad2deg(i - truth[-1])
        rows.append(row)
    return pd.DataFrame(rows)


def print_tests(df):
    d = df[df.used]
    print("eligible", len(d), "of", len(df), "above 9", sum(d.null > 9))
    cut = max(9, d.null.max())
    print(
        "scatter / field gain",
        np.round(np.percentile(d[["rms", "null"]], [0, 50, 90, 100], axis=0), 4),
    )
    print(
        "highest",
        d.sort_values("null")
        .tail(4)[["source_id", "n", "null", "rms"]]
        .to_string(index=False),
    )
    for lab in ["low", "high"]:
        print(
            lab,
            "above 9 and above both",
            sum(d[lab] > 9),
            sum(d[lab] > cut),
            "under a solar mass",
            sum(d[lab + "_mass"] < 1),
        )
        print(
            "wrong sense",
            d[lab + "_flip"].sum(),
            "same sense / 84%",
            round(np.percentile(d[lab + "_same"], 84), 4),
        )
        print(
            np.round(
                np.percentile(
                    d[[lab, lab + "_mass", lab + "_error", lab + "_inclination"]],
                    [5, 16, 50, 84, 95],
                    axis=0,
                ),
                3,
            )
        )


def standards():
    for k, d in read("standards").groupby("source_id"):
        if not k.startswith("23"):
            print(k, scan(d)[0].round(4))
        else:
            h = pd.read_csv(ROOT / "standard-hip.csv")
            h = h[h.accepted]
            for u in (None, h):
                z = Orbit(d, u, BROWN)
                fit = z.fit()
                print(
                    "HD 4747",
                    u is not None,
                    z.describe(fit, 0.82).round(4),
                    diff(z, fit).round(3),
                )


if __name__ == "__main__":
    standards()
    print_tests(trials())


def two_missions():
    from forecast import fit_at

    h = pd.read_csv(ROOT / "matched-hip.csv.gz", dtype={"source_id": str})
    h = h[h.accepted]
    rows = []
    for j, (sid, d) in enumerate(read("controls").groupby("source_id")):
        u = h[h.source_id == sid]
        if len(u) < 15:
            continue
        b = straight(d)

        def base(t):
            return t.assign(al=t.al.to_numpy() - plate(t) @ b + 1.592 * t.par.values)

        x, y = base(d), base(u)
        m = Orbit(x, y)
        fit = m.fit()
        row = [
            sid,
            int(u.hip.iloc[0]),
            len(x),
            len(y),
            m.zero[0] - fit[0],
            m.describe(fit)[5],
        ]
        for mass in [0.368, 1.98]:
            for sign in [1, -1]:
                n = (j * 0.61803399 % 1) * 2 * np.pi
                i = np.arcsin(sini(mass))
                if sign < 0:
                    i = np.pi - i

                def inject(t):
                    return t.assign(al=t.al.values + 1.592 * parvector(t, L2, i, n))

                a = Orbit(inject(x), inject(y))
                f = a.fit()
                row.extend(
                    [
                        a.describe(f)[5],
                        fit_at(a, mass)[0] - f[0],
                        fit_at(a, 1.4)[0] - f[0],
                    ]
                )
        rows.append(row)
    return pd.DataFrame(
        rows,
        columns=["source_id", "hip", "n", "nh", "gain", "mass"]
        + [
            p + s + "_" + c
            for p in ["low", "high"]
            for s in ["p", "n"]
            for c in ["mass", "delta", "heavy"]
        ],
    )
