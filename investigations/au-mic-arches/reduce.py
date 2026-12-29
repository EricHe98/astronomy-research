"""Regenerate all offline inputs from detector products. Never rewrite on verification."""

import argparse

import numpy as np

import irdis
from obtain import catalog, digest, late_rows, name
from ridge import peaks, spine
from stis import BAR, ZERO, bars, median, reduce, strips

WEDGE = [2010, 2011, 2017, 2019, 2020, 2021]
GROUND = [2017, 2018, 2019, 20210903, 2021, 2023, 2024]
KS = ["K20220610", "K20220703", "K20220731"]
INJECT = {2017: 1.336, 2021: 1.759, 2023: 1.964, 2024: 2.056}


def make():
    t = strips(WEDGE)
    out = {"wedge": np.array([median(a) for a in t[0]])}
    out["checks"] = np.array(
        [
            [
                spine(median(b))
                for b in [
                    a[:3],
                    a[3:],
                    ref,
                    *[a[np.arange(6) % 3 != k] for k in range(3)],
                ]
            ]
            for a, ref in zip(*t)
        ]
    )
    for y in BAR:
        a = bars(y)
        out[f"bar{y}"] = median(a)
        out[f"roll{y}"] = np.array([spine(b) for b in a])
    for y in GROUND:
        data, angles, ii = irdis.raw(y)
        v = irdis.process(data, angles)
        if y == 2021:
            # The frozen injection diagnostic used every sixth cube. Use all for the nominal fit.
            data, angles, _ = irdis.raw(y, ii[::6])
            out["sparse"] = median(irdis.process(data, angles).mean(1))
        d = v.mean(1)
        out[f"vlt{y}"] = median(d)
        out[f"split{y}"] = np.array(
            [spine(median(b)) for b in [v[:, 0], v[:, 1], *np.array_split(d, 3)]]
        )
        if y in INJECT:
            for case, kw in [
                ("compact", {}),
                ("diffuse", {"scale": 0.65, "width": 0.23, "height": 0.05}),
            ]:
                injected = irdis.implant(data, angles, INJECT[y], **kw)
                out[case + str(y)] = median(irdis.process(injected, angles).mean(1))
    for y in [*GROUND, *KS]:
        data, angles, ii = irdis.raw(y, central=True)
        v = irdis.process(data, angles)
        d = v.mean(1)
        if y in KS:
            out[y] = median(d)
            out["split" + y] = np.array(
                [spine(median(b)) for b in [v[:, 0], v[:, 1], *np.array_split(d, 3)]]
            )
        else:
            out[f"core{y}"] = spine(median(d))
    out["clean"] = clean_traces()
    out["bar_support"] = np.isfinite(bars(2022, strict=ZERO))
    out["bar_visits"] = bars(2022)
    return {k: a.astype(np.float32) for k, a in out.items()}


def clean_traces():
    w = np.concatenate([reduce(WEDGE, s, strict=ZERO) for s in (3, 1)], axis=1)
    return np.array(
        [spine(median(im)) for im in [*w[2:], *(bars(y, strict=ZERO) for y in BAR)]]
    )


def mask_check():
    """Stress-test the original interpolation with matched bilinear validity masks."""
    w = np.concatenate([reduce(WEDGE, s, strict=True) for s in (3, 1)], axis=1)
    for year, im in [*zip(WEDGE[2:], w[2:]), *((y, bars(y, strict=True)) for y in BAR)]:
        print("Strict", year, peaks(spine(median(im)))[:, 0].round(4))


def depth(y):
    # Keep the same angular library rule at all 11 readout indices.
    images, splits = [], []
    for data, angles in irdis.nightly(y, late_rows(y)):
        v = irdis.process(data, angles)
        d = v.mean(1)
        scans = [median(d)]
        splits.append([median(b) for b in (v[:, 0], v[:, 1], *np.array_split(d, 3))])
        for kw in ({}, {"scale": 0.65, "width": 0.23, "height": 0.05}):
            added = irdis.implant(data, angles, INJECT[y], **kw)
            scans.append(median(irdis.process(added, angles).mean(1)))
        images.append(scans)
    images = np.array(images)
    return {
        f"deep{y}": np.median(images, axis=0),
        f"rest{y}": np.median(images[1:, 0], axis=0),
        f"thirds{y}": np.array([spine(b) for b in np.median(splits, axis=0)]),
        f"dit{y}": np.array([spine(i[0]) for i in images]),
    }


def manifest():
    import hashlib

    rows = [r for year in (2023, 2024) for r in late_rows(year)]
    products = [r["product"] for r in rows]
    hashes = []
    for i, row in zip(products, rows, strict=True):
        with name(i).open("rb") as f:
            hashes.append(hashlib.file_digest(f, "sha256").hexdigest())
        if row.get("late_sha256"):
            assert hashes[-1] == row["late_sha256"], i
    return {"cube_ids": np.array(products), "full_sha256": np.array(hashes)}


def compare(out, filename, write):
    out = {
        k: a.astype(np.float32) if a.dtype.kind != "U" else a for k, a in out.items()
    }
    if write:
        np.savez_compressed(filename, **out)
    else:
        with np.load(filename) as old:
            assert set(old.files) == set(out)
            for k, a in out.items():
                if a.dtype.kind == "U":
                    np.testing.assert_array_equal(a, old[k], err_msg=k)
                    continue
                np.testing.assert_allclose(
                    a, old[k], atol=1e-5, rtol=1e-4, equal_nan=True, err_msg=k
                )
        print("Recovered detector strips and alternate reductions.", filename)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--write", action="store_true", help="regenerate tracked detector strips"
    )
    ap.add_argument(
        "--late", action="store_true", help="replay the two full late H nights on Linux"
    )
    args = ap.parse_args()
    if args.late:
        compare({**manifest(), **depth(2023), **depth(2024)}, "late.npz", args.write)
        raise SystemExit
    for row in catalog():
        if row["status"] == "used":
            assert digest(row["instrument"], row["product"]) == row["sha256"], row[
                "product"
            ]
    mask_check()
    compare(make(), "strips.npz", args.write)
