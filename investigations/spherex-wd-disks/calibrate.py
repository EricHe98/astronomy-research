"""Empirical calibration with field stars, blank sky and distinct ePSF injections."""

import numpy as np
import pandas as pd

from bundle import ROSTER, expand


def robust(x):
    a = np.array(x, float)
    a = a[np.isfinite(a)]
    return 1.4826 * np.median(abs(a - np.median(a))) if len(a) > 1 else 0.0


def visits(t):
    out = np.zeros(len(t), int)
    if len(t):
        start = t[0]
        for i, x in enumerate(t[1:], 1):
            if x - start > 45:
                start = x
                out[i:] += 1
    return out


def data(info):
    x = expand(info["exposures"]).sort_values("mjd").reset_index(drop=True)
    x["v"] = visits(x.mjd.values)
    d = x.query('status=="ok"').copy()
    d["key"] = d.id.str.replace(r"D[1-6]_spx.*", "", regex=True)
    assert d.groupby("key").size().max() <= 2
    mate = d[d.key.duplicated(keep=False)].groupby("key")
    assert (mate.det.max() - mate.det.min() == 3).all()
    assert ((mate.mjd.max() - mate.mjd.min()) * 86400 < 0.01).all()
    d["pair"] = d.key.duplicated(keep=False)
    return d


def references(x):
    rows = []
    for n, d in x.items():
        for j in range(4):
            if f"star{j}" not in d:
                continue
            t = d.loc[:, ["det", "wl", "v", f"star{j}", f"se{j}"]].dropna().copy()
            t.columns = ["det", "wl", "v", "f", "e"]
            # Reference selection is independent of target flux. Divide each
            # detector in two to avoid comparing different spectral slopes.
            t["half"] = t.wl > t.det.map({1: 0.93, 2: 1.375, 3: 2.03, 4: 3.12, 5: 4.115, 6: 4.71})
            for (k, h), g in t.groupby(["det", "half"]):
                if len(g) < 10 or g.f.median() < 5 * g.e.median():
                    continue
                # Fit a common slope, compare visit intercepts at band centre.
                w0 = g.wl.median()
                slope = np.polyfit(g.wl - w0, g.f, 1)[0]
                y = g.f - slope * (g.wl - w0)
                m = y.groupby(g.v).median()[g.groupby("v").size() >= 4]
                if len(m) >= 2:
                    rows.append([n, j, k, h, len(m), (m.iloc[-1] - m.iloc[0]) / y.median()])
    return pd.DataFrame(rows, columns=["wd", "ref", "det", "half", "N", "delta"])


def calibration(x):
    t = references(x)
    # One reference vote per detector. Use the observed change directly as a
    # one-visit floor, leaving inter-epoch systematics in the noise budget.
    field = t.groupby(["wd", "ref", "det"]).delta.median().reset_index()
    floor = {}
    for det in range(1, 7):
        y = field[field.det == det].delta
        floor[det] = max(0.02, robust(y), abs(np.median(y)) if len(y) else 0.02)
    stats = []
    for n, d in x.items():
        ir = d[d.det > 3]
        v = ir.groupby(["v", "det"])
        med = v[["flux", "wide", "jitter", "transfer", "corr"]].median()
        good = v.size() >= 4
        med = med[good]
        scale = med.flux.abs().median()
        # Sign-coherent profile bias per window, not scatter of individual pixels.
        widen = abs(med.wide - med.flux).median() / scale
        jitter = med.jitter.median() / scale
        leak = np.max(abs(med.transfer - 1))
        limit = max(0.1, 2 * np.median([floor[k] for k in (4, 5, 6)]))
        high = ir["corr"].max()
        # Independent offset injections at near-neighbour positions. Scale the
        # transfer to the measured brightness of the nearest neighbour.
        xtalk = 0.0
        if high > 0:
            xtalk = ir.cross_talk.dropna().median() * abs(ir.nbflux.median()) / scale
            if not np.isfinite(xtalk):
                xtalk = np.inf
        ok = bool(high < 0.8 and max(widen, jitter, leak, xtalk) < limit)
        stats.append(
            {
                "wd": n,
                "corr": high,
                "wide": widen,
                "jitter": jitter,
                "leak": leak,
                "xtalk": xtalk,
                "limit": limit,
                "blend_ok": ok if high > 0 else True,
            }
        )
    return floor, pd.DataFrame(stats).set_index("wd"), field


def diagnostic(x):
    floor, screen, field = calibration(x)
    print("Field controls, number per detector", field.groupby("det").size().to_dict())
    print("Empirical floors", floor)
    print(
        "Withheld references", field.query("ref>=2").groupby("det").delta.agg(["size", "median", robust])
    )
    print(screen.loc[screen.index.isin(ROSTER[ROSTER.group == "case"].index)].round(4))
    ratio = blanks(x)
    print("Blank groups", len(ratio), np.median(ratio), robust(ratio), sum(np.array(ratio) > 3))
    return screen


def blanks(x):
    ratio = []
    for g in x.values():
        for _, r in g[g.det > 3].groupby(["det", "v"]):
            for k in range(3):
                q = r[f"blank{k}"].dropna()
                if len(q) < 5:
                    continue
                e = max(robust(q), r[f"be{k}"].median()) / np.sqrt(len(q)) * 1.253
                if e > 0:
                    ratio.append(q.median() / e)
    return np.array(ratio)


if __name__ == "__main__":
    from bundle import load

    obj = load()
    diagnostic({n: data(s) for n, s in obj["stars"].items()})
