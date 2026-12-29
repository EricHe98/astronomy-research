"""Build the measurement ledger and check calibration without scoring the two disks."""

from pathlib import Path
import numpy as np
import pandas as pd
from obtain import C, ROOT, TARGET, BENCH, controls
from reduce import process, gather
from shape import calibrate, track, broadening, P
from inject import score


def references():
    groups = [controls(j) for j in range(2)]
    ids = sum(groups, [])
    assert not set(ids) & set(TARGET + BENCH) and len(set(ids)) == len(ids)
    chunks = [r[i : i + 8] for r in groups for i in range(0, len(r), 8)]
    ref = gather(chunks, reference=True)
    b = process(BENCH)
    return ids, combine([ref, b])


def combine(inputs):
    return tuple(
        pd.concat(items, ignore_index=k < 2) for k, items in enumerate(zip(*inputs))
    )


def control(sc, px, ids):
    d, z = calibrate(sc, px, ids, True)
    print("Field stars, crossings and raw / leave-star-out median RMS")
    sub = d[d.sid.isin(ids)]
    sd = sub.groupby("sid")[["raw", "res"]].std()
    print(len(sd), len(sub), sd.median().round(6).values, "max", sd.res.max())
    print(sub.groupby("cls").res.agg(["size", "median", "std"]))
    df = d[d.sid == BENCH[0]]
    t = 2000 + (df.mjd.values - 51544.5) / 365.25
    axis = (
        201.61 + (164.05 - 201.61) * (t - 2014.0679) / (2019.0521 - 2014.0679)
    ).mean() % 180
    print("DF Tau", len(df), broadening(df), axis)
    aw = d[d.sid == BENCH[1]].dropna(subset=["al"])
    print("AW Per", len(aw), track(aw)[:2])
    assert (
        abs((broadening(df)[0] - axis + 90) % 180 - 90) < 25
        and abs(track(aw)[0] - 85) < 25
    )
    out = score(d, z, ids)
    print("Passed / tested by injected bright-state light fraction")
    print(out.groupby("flux")["pass"].agg(["sum", "size"]))
    print(out.groupby(["flux", "mas"])["pass"].sum().unstack())
    print("Undefined fits retained as misses", out.z.isna().sum())
    return out


def save(tables, file):
    sc, px, au = tables
    # Keep all accepted CCD profiles and their parent scans, not the AC pixels.
    # ast metrology is absent by design for reference stars.
    d = {}
    for k, tab in zip(["s", "p", "a"], [sc, px, au.rename_axis("sid").reset_index()]):
        for name in tab:
            typ = (
                "U19"
                if name in ["tid", "sid"]
                else (np.float32 if name in P else float)
            )
            d[k + "_" + name] = tab[name].to_numpy(dtype=typ)
    np.savez_compressed(file, **d)


def load(file):
    with np.load(file, allow_pickle=False) as f:
        return tuple(
            pd.DataFrame(
                {
                    n[2:]: f[n].astype(float) if f[n].dtype.kind == "f" else f[n]
                    for n in f.files
                    if n.startswith(k + "_")
                }
            )
            for k in ["s", "p", "a"]
        )


def training(tables, ids):
    from tests import split, solve

    d, _ = calibrate(*tables[:2], ids)
    for sid, pa in zip(TARGET, [114, 107]):
        x = d[d.sid == sid]
        keep = split(x)
        x = x[keep]
        print(
            "Training only",
            sid,
            len(x),
            np.percentile(x.mag, [0, 10, 50, 90, 100]),
            x.color.describe().round(3).to_dict(),
        )
        print(solve(x, pa, np.percentile(x.mag, 10), flips=8192))
        print("overall width", broadening(x))
        print("position", track(x.dropna(subset=["al"]))[:2])


def diagnostic_codes(sc, px, fields, sm):
    from obtain import data, vector

    chunks = [f[i : i + 8] for f in fields for i in range(0, len(f), 8)] + [
        BENCH,
        TARGET,
    ]
    img = pd.concat(
        [
            data(b, "EPOCH_IMAGE")[
                [
                    "transit_id",
                    "source_id",
                    "ccd_proc_flags",
                    "ccd_acq_flags",
                    "scan_pos_angle",
                ]
            ]
            for b in chunks
        ]
    ).set_index("transit_id")
    flags = np.array([vector(t) for t in img.ccd_proc_flags], dtype=np.int32)
    assert flags.shape == (len(img), 20) and img.index.is_unique

    def get(tid, i):
        k = img.index.get_indexer(tid)
        assert k.min() >= 0
        return np.stack([flags[k, i], flags[k, i + 10]], axis=1).astype(np.int16)

    phot = data(TARGET, "EPOCH_PHOTOMETRY").set_index("transit_id")
    selected = set(sc[sc.n >= 3].tid)
    reasons = []
    for row in img[img.source_id.isin(TARGET)].sort_index().itertuples():
        tid = row.Index
        if tid not in phot.index:
            why = "no G row"
        elif (
            phot.loc[tid, "g_n_obs"] < 3 or not phot.loc[tid, "g_flux_over_error"] >= 10
        ):
            why = "G quality"
        elif np.isfinite(vector(row.scan_pos_angle)[2:]).sum() < 3:
            why = "angles"
        elif tid not in selected:
            why = "repeat or strips"
        else:
            why = "included"
        reasons.append([tid, row.source_id, why])
    return dict(
        af_flags=get(px.tid, px.strip.to_numpy(int)),
        mapper_flags=get(sm.tid, 0),
        selection=np.array(reasons),
    )


def products():
    from polar import aligned, blocks_for, crops
    from mapper import build
    from obtain import near
    from external import ground, match

    fields = [controls(j) for j in range(2)]
    sc, px, au = load(C / "all.npz")
    sm = build(sc, True)
    with np.load(C / "all.npz") as data:
        products = dict(data)
    products.update(diagnostic_codes(sc, px, fields, sm))
    products["sm_id"] = sm.tid.to_numpy("U19")
    products["sm_pix"] = sm[P].to_numpy(np.float64)
    for j, key in enumerate(TARGET):
        f = crops(j)
        rows = aligned(f)
        assert len(rows) == [30, 8][j]
        products[f"blocks{j}"] = blocks_for(rows)
        for col in ("id", "wave", "pa", "t"):
            products[f"obs{j}_{col}"] = f[col].to_numpy(
                str if col in ("id", "wave") else float
            )
        products[f"field{j}"] = np.asarray(fields[j])
        nearstars = near(j).sort_values("source_id")
        products[f"neighbors{j}"] = nearstars.source_id.to_numpy("U19")
        products[f"sky{j}"] = nearstars[
            ["ra", "dec", "phot_g_mean_mag", "bp_rp", "parallax", "ruwe"]
        ].to_numpy(float)
        ties = match(ground(j), sc[(sc.sid == key) & (sc.n >= 3)])
        products[f"match{j}"] = ties.tid.to_numpy("U19")
        products[f"band{j}"] = ties.band.to_numpy(str)
        products[f"asas{j}"] = ties[["gtime", "flux", "n"]].to_numpy(float)
    return products


def export():
    out = C / "scans.npz"
    np.savez_compressed(out, **products())
    print("Archive rebuild", out, out.stat().st_size)
    if (ROOT / "scans.npz").exists():
        with np.load(out) as a, np.load(ROOT / "scans.npz") as b:
            assert set(a.files) == set(b.files)
            for k in a.files:
                if a[k].dtype.kind in "fc":
                    np.testing.assert_allclose(
                        a[k], b[k], rtol=1e-5, atol=1e-10, equal_nan=True, err_msg=k
                    )
                else:
                    np.testing.assert_array_equal(a[k], b[k], err_msg=k)
        print("All arrays match within reduction tolerance")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=["calibrate", "train", "export"])
    args = parser.parse_args()
    if args.stage == "export":
        export()
        raise SystemExit(0)
    ids, tables = references()
    if args.stage == "calibrate":
        save(tables, C / "reference.npz")
        sc, px, _ = load(C / "reference.npz")
        control(sc, px, ids).to_csv(C / "control.csv", index=False)
    else:
        save(combine([tables, process(TARGET)]), C / "all.npz")
        training(load(C / "all.npz"), ids)
