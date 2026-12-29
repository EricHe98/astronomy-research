"""Regenerate all offline inputs from detector products. Never rewrite on verification."""

import argparse

import numpy as np

import irdis
from obtain import catalog, digest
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


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--write", action="store_true", help="regenerate tracked detector strips"
    )
    args = ap.parse_args()
    for row in catalog():
        if row["status"] == "used":
            assert digest(row["instrument"], row["product"]) == row["sha256"], row[
                "product"
            ]
    mask_check()
    out = make()
    if args.write:
        np.savez_compressed("strips.npz", **out)
    else:
        with np.load("strips.npz") as old:
            assert set(old.files) == set(out)
            for k, a in out.items():
                np.testing.assert_allclose(
                    a, old[k], atol=1e-5, rtol=1e-4, equal_nan=True, err_msg=k
                )
        print("Recovered detector strips and alternate reductions.")
