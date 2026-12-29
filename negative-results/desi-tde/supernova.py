"""Independent spectral comparisons. Uses the SNID library, not SNID rlap."""

import hashlib
import json
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d, median_filter
from scipy.stats import binned_statistic

HERE = Path(__file__).resolve().parent
C = HERE.parents[1] / "data/cache"
LIB = C / "templates-2.0.tgz"
URL = "https://people.lam.fr/blondin.stephane/software/snid/templates-2.0.tgz"
SHA = "0771709e7ba50a74d9bfee20ac0058274e1f102710595eb13055bdf8089e77f3"
D = pd.read_csv(HERE / "dispositions.csv", dtype={"targetid": str}).set_index("rank")
DL = np.log(4) / 1024
W = 2500 * np.exp((np.arange(1024) + 0.5) * DL)
BANDS = [(3800, 6250), (6350, 8350)]


def library():
    if not LIB.is_file():
        import requests

        q = requests.get(URL, timeout=90)
        q.raise_for_status()
        assert hashlib.sha256(q.content).hexdigest() == SHA
        LIB.parent.mkdir(exist_ok=True, parents=True)
        LIB.write_bytes(q.content)
    assert hashlib.sha256(LIB.read_bytes()).hexdigest() == SHA
    spectra = []
    names = []
    with tarfile.open(LIB) as tf:
        for f in tf:
            if not f.name.endswith(".lnw"):
                continue
            raw = tf.extractfile(f).read().decode("ascii").splitlines()
            h = raw[0].split()
            wave = np.loadtxt(raw[-1024:])
            dates = np.array(raw[-1025].split()[1:], float)
            assert len(dates) == int(h[0]) and wave.shape == (1024, 1 + len(dates))
            assert np.max(abs(wave[:, 0] - W)) < 0.02
            spectra.extend(wave[:, 1:].T)
            names.extend((h[5], h[7], float(day)) for day in dates)
    raw = np.array(spectra)
    valid = raw != 0
    extent = np.c_[valid.argmax(1), 1023 - valid[:, ::-1].argmax(1)]
    x = gaussian_filter1d(raw, 2, axis=1) - gaussian_filter1d(raw, 25, axis=1)
    # Return only intervals with actual library data, not padded zeros.
    return x, extent, names


def observed(raw):
    w, f, v, m = raw
    use = (m == 0) & (v > 0) & np.isfinite(f)
    edges = np.r_[W, W[-1] * np.exp(DL)] * np.exp(-DL / 2)
    a = binned_statistic(w[use], f[use], statistic="median", bins=edges)[0]
    valid = np.isfinite(a)
    out = []
    for lo, hi in BANDS:
        j = np.flatnonzero((W >= lo) & (W <= hi))
        b = j[valid[j]]
        assert b.size > 0.90 * len(j)
        y = np.interp(j, b, a[b])
        y = median_filter(y, 3)
        gray = gaussian_filter1d(y, 25)
        z = (gaussian_filter1d(y, 2) - gray) / np.maximum(gray, np.median(gray) * 0.25)
        out.append((j, z))
    return out


def scores(obs, lib):
    x, extent, names = lib
    shifts = np.arange(
        int(np.ceil(np.log(1.01) / DL)), 1 + int(np.floor(np.log(1.45) / DL))
    )
    cols = []
    valid = True
    for j, y in obs:
        lo = j.min() - shifts
        hi = j.max() - shifts
        valid = (
            valid
            & (extent[:, 0, None] <= lo + int(0.05 * len(y)))
            & (extent[:, 1, None] >= hi - int(0.05 * len(y)))
        )
        # Sliding positive regression of the fixed template. No phase warping.
        from scipy.signal import fftconvolve

        cross = fftconvolve(
            x[:, lo.min() : hi.max() + 1], y[None, ::-1], mode="valid", axes=1
        )[:, ::-1]
        acc = np.column_stack([np.zeros(len(x)), np.cumsum(x * x, axis=1)])
        s2 = acc[:, hi + 1] - acc[:, lo]
        valid = valid & (s2 > 1.0e-5)
        cols.append((cross, s2, y @ y))
    b, s, t = cols[0]
    c, r, q = cols[1]
    corr = lambda a, v, w: np.where(
        valid, a / np.sqrt(w * np.maximum(1e-8, v)), -np.inf
    )
    blue = corr(b, s, t)
    red = corr(c, r, q)
    joint = corr(b + c, s + r, t + q)
    z = np.expm1(shifts * DL)

    def top(arr, fixed=None):
        if fixed is None:
            ind = arr.argmax(1)
        else:
            ind = np.full(len(arr), abs(z - fixed).argmin())
        seen = set()
        out = []
        vals = arr[np.arange(len(ind)), ind]
        for j in np.argsort(-vals):
            k = ind[j]
            name, kind, phase = names[j]
            if not np.isfinite(vals[j]):
                break
            if name in seen:
                continue
            seen.add(name)
            amp = max(0, b[j, k] / s[j, k])
            gain = (2 * amp * c[j, k] - amp**2 * r[j, k]) / q
            out.append(
                (
                    name,
                    kind,
                    phase,
                    z[k],
                    blue[j, k],
                    red[j, k],
                    joint[j, k],
                    gain,
                    amp,
                    j,
                    shifts[k],
                )
            )
        return pd.DataFrame(
            out, columns="name type phase z blue red joint gain scale j shift".split()
        )

    return top, blue, joint


def rawspec(i, tid=None):
    records = json.loads((C / "prior" / f"{i}.json").read_text())
    records = [
        r
        for r in records
        if r["_dr"] == "DESI-DR1"
        and str(r["targetid"]) == (tid or D.loc[i].targetid)
        and (tid or r["survey"] == D.loc[i].survey)
    ]
    if tid is None:
        # Four TARGETIDs have two DESI main-program spectra. Identify the
        # exact catalogue reduction (do not select by the transient fit).
        records = [
            r for r in records if abs(float(r["redshift"]) - D.loc[i].z_desi) < 1.0e-8
        ]
    (rec,) = records
    with np.load(C / "prior" / f"{i}.npz") as a:
        return [a[rec["sparcl_id"] + v] for v in ("wavelength", "flux", "ivar", "mask")]


def cohort():
    """Map the ledger and named Table 2 Ia standards to distinct, traceable rows."""
    import earlier

    cases = [
        (
            int(i),
            str(q.targetid),
            str(q.known) if pd.notna(q.known) else "",
            q.z_desi,
            np.nan,
        )
        for i, q in D.iterrows()
    ]
    controls = [
        (i, tid, name, z, zt) for i, name, tid, ra, dec, zt, z in earlier.standards()
    ]
    assert len(controls) == 59
    return pd.DataFrame(
        cases + controls, columns="rank targetid label catalog tns".split()
    ).sort_values("rank")


def bands():
    return [np.flatnonzero((W >= lo) & (W <= hi)) for lo, hi in BANDS]


def search(obs, zcat, lib):
    top, b, j = scores(obs, lib)
    a = top(b)
    rival = a[~a.type.str.startswith("Ia")].head(1)
    joint = top(j)
    fixed = top(j, zcat)
    assert len(a) >= 5 and len(rival) and len(fixed)
    return pd.concat(
        [
            a.head(5).assign(test="blue"),
            rival.assign(test="alternative"),
            joint.head(1).assign(test="joint"),
            fixed.head(1).assign(test="catalog"),
        ],
        ignore_index=True,
    )


def verdicts(table):
    out = []
    for i, a in table[table.test == "blue"].groupby("rank"):
        assert len(a) == 5 and a.name.nunique() == 5
        k = a.type.str.startswith("Ia")
        b = a.blue.median()
        r = a.red.median()
        gain = a.gain.median()
        width = a.z.max() - a.z.min()
        yes = (
            k.iloc[0]
            and k.sum() >= 4
            and width <= 0.03
            and b > 0.70
            and r > 0.70
            and gain > 0
            and (a.gain > 0).sum() >= 3
        )
        out.append(
            (
                i,
                a.type.iloc[0],
                int(k.sum()),
                a.z.median(),
                width,
                b,
                r,
                gain,
                int((a.gain > 0).sum()),
                bool(yes),
            )
        )
    return pd.DataFrame(
        out, columns="rank first nIa z dz blue red gain n_up passes".split()
    ).set_index("rank")


def lookup(w):
    return [(j, y) for j, y in zip(bands(), np.split(w, [len(bands()[0])]))]


def pack(path):
    lib = library()
    ids = cohort()
    grid = np.concatenate(bands())
    records = []
    ys = []
    for r in ids.itertuples():
        obs = observed(rawspec(r.rank, r.targetid if r.rank > 10000 else None))
        obs = [(j, y.astype("f4").astype(float)) for j, y in obs]
        a = search(obs, r.catalog, lib)
        a["rank"] = r.rank
        records.append(a)
        ys.append(np.concatenate([y for j, y in obs]))
        if len(records) % 30 == 0:
            print(len(records), "DESI spectra checked", flush=True)
    table = pd.concat(records, ignore_index=True)
    # Retain the template sections for all fitted comparisons on the seven
    # worked examples. A full rerank uses the original fingerprinted library.
    used = table["rank"].isin([1, 2, 3, 8, 9, 11, 18])
    segments = np.stack([lib[0][k.j, grid - k.shift] for k in table[used].itertuples()])
    ver = verdicts(table)
    print(ver.loc[[1, 2, 3, 8, 9, 11, 18, 283]].round(3))
    print(ver.groupby([ver.index > 10000, "passes"]).size())
    print("Matched", ver[ver.passes].index.tolist())
    packet = {
        "spectra": np.array(ys, dtype="f4"),
        "segments": segments.astype("f4"),
        "measured": np.flatnonzero(used),
        "cohort": ids.to_csv(index=False, lineterminator="\n"),
        "matches": table.to_csv(index=False, lineterminator="\n", float_format="%.12g"),
    }
    np.savez_compressed(path, **packet)


def audit(p, full=False):
    import io

    ids = pd.read_csv(io.StringIO(str(p["cohort"])), dtype={"targetid": str})
    table = pd.read_csv(io.StringIO(str(p["matches"])))
    all_r = ids["rank"].to_numpy()
    assert len(ids) == 183 and ids.targetid.nunique() == 183 and ids["rank"].is_unique
    assert dict(zip(ids["rank"][:124], ids.targetid[:124])) == D.targetid.to_dict()
    assert np.array_equal(table["rank"].to_numpy(), np.repeat(all_r, 8))
    assert (
        table.test.to_numpy().reshape(-1, 8)
        == ["blue"] * 5 + ["alternative", "joint", "catalog"]
    ).all()
    assert (
        np.isfinite(table[["z", "blue", "red", "joint", "gain", "scale"]]).all().all()
    )
    assert np.allclose(table.z, np.expm1(DL * table["shift"]), rtol=1e-9)
    assert np.all(
        np.abs(
            np.log1p(table.loc[table.test == "catalog", "z"].values)
            - np.log1p(ids.catalog.to_numpy())
        )
        <= DL / 2 + 1e-8
    )
    ys = dict(zip(all_r, p["spectra"]))
    cut = len(bands()[0])
    pieces = {}
    for k, t in zip(p["measured"], p["segments"].astype(float)):
        q = table.iloc[k]
        y = ys[q["rank"]].astype(float)
        a = max(0.0, y[:cut] @ t[:cut] / (t[:cut] @ t[:cut]))
        corr = lambda l: (
            np.dot(y[l], t[l]) / np.linalg.norm(y[l]) / np.linalg.norm(t[l])
        )
        gain = 1 - np.sum((y[cut:] - a * t[cut:]) ** 2) / np.sum(y[cut:] ** 2)
        np.testing.assert_allclose(
            [a, corr(slice(cut)), corr(slice(cut, None)), corr(slice(None)), gain],
            q[["scale", "blue", "red", "joint", "gain"]].to_numpy(float),
            rtol=2e-5,
            atol=1e-6,
        )
        pieces[k] = t
    if full:
        lib = library()
        for r in ids.itertuples():
            a = search(lookup(ys[r.rank].astype(float)), r.catalog, lib)
            q = table[table["rank"] == r.rank]
            assert list(a.name) == list(q.name) and list(a.j) == list(q.j)
            np.testing.assert_allclose(
                a[["blue", "red", "joint", "gain"]],
                q[["blue", "red", "joint", "gain"]],
                rtol=2e-5,
                atol=1e-6,
            )
    ver = verdicts(table)
    print("Coherent Ia matches", ver[ver.passes].index.tolist())
    return ids, table, ver, ys, pieces
