"""Assemble the comparison material. No fitted disk predictions here."""

import re
import tarfile

import numpy as np
import pandas as pd

from archive import C, get, names
from scene import gaia, offset, scene

ZERO = np.array([309.540, 171.787]) * 1e6


def irac_log():
    p = C / "2508.13119manuscript.tex"
    if not p.exists():
        file = get(C / "noor.tar.gz", "https://arxiv.org/src/2508.13119")
        with tarfile.open(file) as t:
            src = next(x for x in t if x.name.endswith("manuscript.tex"))
            p.write_bytes(t.extractfile(src).read())
    a = (
        p.read_text(encoding="utf-8")
        .split("Observation log of")[1]
        .split("IRAC channels 1 and 2 light curves")[0]
    )
    # The printed table runs down two columns. Reset both at each repeated header.
    out = []
    alias = {
        "0307+078": "0307+077",
        "0347+162": "J0347+1624",
        "0510+231": "J0510+2315",
        "0644-035": "J0644-0352",
        "2100+212": "J2100+2122",
        "1541+651": "1541+650",
        "0536-479": "J0537-4758",
    }
    for block in a.split(r"\begin{tabular}")[1:]:
        body = block.split(r"\end{tabular}")[0].split(r"\hline")
        last = ["", ""]
        if len(body) < 3:
            continue
        for row in body[-2].replace("$-$", "-").split(r"\\"):
            if "&" not in row:
                continue
            cells = [x.strip() for x in row.split("&")]
            for j in range(2):
                fields = cells[j * 4 : j * 4 + 4]
                if len(fields) < 4:
                    continue
                n, date, *bands = fields
                if n:
                    last[j] = alias.get(n, n)
                if last[j] not in names or not date:
                    continue
                vals = []
                for col in bands:
                    m = re.findall(r"\d+(?:\.\d+)?", col)
                    vals += list(map(float, m)) if len(m) == 2 else [None, None]
                out.append([last[j], float(date)] + vals)
    return pd.DataFrame(out, columns=["wd", "mjd", "f1", "e1", "f2", "e2"])


def windows(t, span=45):
    a = np.array(t)
    key = np.zeros(len(a), int)
    if len(a):
        start = a[0]
        for i, x in enumerate(a[1:], 1):
            key[i] = key[i - 1]
            if x - start > span:
                key[i] += 1
                start = x
    return key


def mad(x):
    a = np.array(x, float)
    a = a[np.isfinite(a)]
    return 1.4826 * np.median(abs(a - np.median(a))) if len(a) > 1 else 0.0


def history(n, mission):
    a, _b, pos = gaia(n)
    g = a.iloc[0]
    t = pd.read_csv(
        C / n / (mission + ".csv"), dtype={"moon_masked": str, "cc_flags": str, "source_id": str}
    )
    if t.empty:
        return [], {"rows": 0}
    if mission == "mep":
        t.columns = t.columns.str.replace("_ep$", "", regex=True)
    year = 2000 + (t.mjd.values - 51544.5) / 365.25
    t["sep"] = np.linalg.norm(
        offset(t, pos) - (year[:, None] - 2016) * np.array([g.pmra, g.pmdec]) / 1000, axis=1
    )
    target = t[t.sep < 3.0].sort_values("sep").drop_duplicates("mjd").sort_values("mjd").copy()
    qa = (
        (target.saa_sep > 5)
        & (target.qi_fact > 0.5)
        & (target.cc_flags.str[:2] == "00")
        & (target.moon_masked.str[:2] == "00")
    )
    if "qual_frame" in target:
        qa &= target.qual_frame > 5

    def flags(q):
        return {f"{i},{j}": int(c) for (i, j), c in q.groupby(["na", "nb"]).size().items()}

    x = target[qa].copy()
    info = {
        "rows": len(t),
        "matched": len(target),
        "good": len(x),
        "flags": flags(target),
        "clean": flags(x),
    }
    if not len(x):
        return [], info
    # Retain low and negative band measurements of sources detected in either band.
    # Local zero point from catalogue flux/magnitude pairs, robust to rounding.
    for j in [1, 2]:
        k = "w" + str(j)
        valid = (t[k + "flux"] > 0) & t[k + "sigmpro"].notna()
        q = t.loc[valid, k + "mpro"] + 2.5 * np.log10(t.loc[valid, k + "flux"])
        zp = q.median()
        if not np.isfinite(zp):
            continue
        info[k] = [float(zp), float(mad(q)), len(q)]
        scale = ZERO[j - 1] * 10 ** (-0.4 * zp)
        x["f" + str(j)] = x[k + "flux"] * scale
        x["e" + str(j)] = x[k + "sigflux"] * scale
    rows = []
    for _, w in x.groupby(windows(x.mjd)):
        row = {
            "wd": n,
            "mission": mission,
            "mjd": w.mjd.median(),
            "lo": w.mjd.min(),
            "hi": w.mjd.max(),
            "count": len(w),
            "na1": int((w.na == 1).sum()),
            "multiple": int((w.nb > 1).sum()),
        }
        for j in ["1", "2"]:
            if "f" + j not in w:
                continue
            ok = w["e" + j].gt(0) & np.isfinite(w["f" + j])
            f = w.loc[ok, "f" + j].values
            err = w.loc[ok, "e" + j].values
            row["n" + j] = len(f)
            if len(f):
                row["f" + j] = np.median(f)
                row["e" + j] = max(
                    0.02 * abs(np.median(f)), 1.253 * max(mad(f), np.median(err)) / len(f) ** 0.5
                )
        rows.append(row)
    return rows, info


def atmospheres():
    grids = {}
    for k in ["DA", "DB"]:
        p = get(
            C / ("Table_" + k), "https://www.astro.umontreal.ca/~bergeron/CoolingModels/Tables/Table_" + k
        )
        rows = [a.split() for a in p.read_text().splitlines() if re.match(r"^\s*\d+\.?\s+8\.0\s", a)]
        grids[k] = np.array(rows)[:, [0, 38, 39, 40, 10, 11, 12, 17, 18]].astype(float).tolist()
        assert len(grids[k]) > 40
    return grids


def response():
    out = []
    for i in [1, 2]:
        p = get(
            C / f"w{i}.txt",
            f"https://wise2.ipac.caltech.edu/docs/release/allsky/expsup/figures/RSR-W{i}.txt",
        )
        out.append(np.loadtxt(p)[:, :2].tolist())
    return out


def crossmatch(n):
    a, b, pos = gaia(n)
    g = a.iloc[0]

    def record(t):
        return t.drop(columns="sep").round(10).to_dict("records")

    info = {f"dr{v}": record(t[t.sep <= 20.0]) for v, t in [(3, a), (4, b)]}
    m = pd.read_csv(C / n / "mass.csv", dtype={"designation": str, "cc_flg": str})
    yr = 2000 + (m.jdate.values - 2451545.0) / 365.25
    m["sep"] = np.linalg.norm(
        offset(m, pos) - (yr[:, None] - 2016) * np.array([g.pmra, g.pmdec]) / 1000, axis=1
    )
    info["mass"] = record(m[m.sep < 1.6].sort_values("sep"))
    w = pd.read_csv(C / n / "wise.csv", dtype={"source_id": str, "cc_flags": str})
    w["sep"] = np.linalg.norm(offset(w, pos) + 5.5 * np.array([g.pmra, g.pmdec]) / 1000, axis=1)
    info["wise"] = record(w[w.sep < 20].sort_values("sep"))
    # SEIP lists are coadds. Retain the field and a 2010 reference
    # separation without turning these entries into additional epochs.
    ir = pd.read_csv(C / n / "irac.csv", dtype={"objid": str})
    ir["sep2010"] = np.linalg.norm(offset(ir, pos) + 0.006 * np.array([g.pmra, g.pmdec]), axis=1)
    info["seip"] = ir.loc[ir.sep2010 < 20].sort_values("sep2010").round(8).to_dict("records")
    s = scene(n)
    info["fit_sources"] = [
        (x, *np.round(z, 4), *np.round(u, 6)) for x, z, u in zip(s["ids"], s["xy"], s["pm"])
    ]
    info["refs"] = [s["ids"][i] for i in s["ctrl"]]
    info["nearest"] = round(float(np.min(s["rad"][1:], initial=999)), 3)
    return info
