"""Reduce public products to compact, phase-complete profiles and audit tables.
Run only after the raw-data steps. The offline verifier never opens the cache.
"""

import numpy as np
from scipy.optimize import brentq
from scipy.ndimage import gaussian_filter1d
from astropy.io import fits
from obtain import C, fields, infield, manifest, roots, where
from imaging import EPOCH, RB, getready, levels, loadst, motion, rotate, scan_one
from validation import apply, cache, direct, index, mapstack, other, std
from forecast import DIST, PHASE, RATE, REF
from geometry import RAD, geometry, position
from orbits import pointing
import hashlib, csv, warnings, argparse
from pathlib import Path
from geometry import known, offset
from imaging import derived


def digest(arrays):
    h = hashlib.sha256()
    for a in arrays:
        h.update(np.ascontiguousarray(a).tobytes())
    return h.hexdigest()


def halves(v):
    return np.stack([s.mean(axis=0) for s in np.array_split(v, 2)])


def train(out):
    # Discovery search, all angular rates, all phases, every fitted radius
    rates = np.r_[891:902, 0, -896, 810, 920, 1000]
    out["rates"] = rates
    data = [getready(i) for i in range(16)]
    out["stacks"] = np.stack([loadst(i)[:2].mean(axis=1) for i in range(16)])
    out["t25"] = np.stack([g["t"] for g in data])
    out["a25"] = np.stack([g["a"] for g in data])
    out["p25"] = np.array(
        [pointing(j // 10, g["t"].mean()) for j, g in enumerate(data)]
    )
    out["fix25"] = np.array([g["fix"] for g in data])
    for k, obs in enumerate([data[:10], data[10:]]):
        v, t, dr = levels(k)
        out[f"grid{k}"] = np.array(
            [halves(rotate(v, (t - EPOCH[k]) * n)) for n in rates], dtype="<f2"
        )
        checks = np.concatenate(
            [
                scan_one(g, (np.array(RB)[:, None] + np.arange(-4, 5) * 200).ravel())
                for g in obs
            ]
        )
        d = gaussian_filter1d(checks, 2.6, axis=-1, mode="wrap")
        out[f"ctrl{k}"] = np.array(
            [
                halves(rotate(d[:, 9 * i : 9 * i + 9], (t - EPOCH[k]) * motion(r)))
                for i, r in enumerate(RB)
            ],
            dtype="<f2",
        )
        out[f"inject{k}"] = np.array(
            [halves(v) for v in np.load(derived(f"inject{k}.npz"))["cube"]]
        )
        # Store differential ephemeris comparisons, including the first 75052 track.
        ts = np.concatenate([z["t"] for z in obs])
        a, b, S = geometry(k, ts)
        out[f"jpl{k}"] = np.array(
            [
                (np.linalg.inv(S) @ known(k, ts, code)[..., None])[..., 0]
                * b[:, None]
                / RAD
                for code in [706, 707, 708, 75052]
            ]
        )
        out[f"S{k}"] = S
        out[f"range{k}"] = b


def reserve(out):
    obs = [cache(r) for r in fields()]
    for key in ["t", "a", "S", "b", "fix", "noise", "h"]:
        out[key] = np.array([g[key] for g in obs])
    # Narrow angular strips suffice for all seven primary and seven additional radii.
    out["ring"] = np.stack([v["z"][:, 7:15] for v in obs])
    out["rr"] = obs[0]["rr"][7:15]
    out["crops"] = np.array(mapstack(obs), dtype="<f4")
    out["p26"] = np.array([pointing(2, g["t"].mean()) for g in obs])
    out["std"] = np.array([std(r)[7:15] for r in fields()])
    u = position(2, 799, out["t"].ravel())
    out["native"] = np.array([direct(r) for r in fields()], dtype="<f4")
    out["jpl2"] = known(2, np.array([61321.11]), 75052)[0]
    out["sky"] = offset(u[0], u).reshape(10, 10, 2)
    out["slopes"] = np.stack(
        [
            np.array([apply(g, DIST[2], n, 0, obs[0]["a"][0]) for g in obs]).sum(0)
            for n in [0, -896, 810, 860, RATE[2], 930, 1000]
        ]
    )
    # Check the highest peaks for the supplementary 606–619 turns outside the main grid.
    for i in [606, 607, 608, 609, 610, 611, 619]:
        n = (360 * i + np.diff(PHASE)[0]) / np.diff(REF)[0]
        rad = brentq(lambda r: motion(r) - n, 54500, 57500)
        out["ext" + str(i)] = sum(apply(g, rad, n, PHASE[0]) for g in obs)


def audit(out, dest):
    rows = []
    allobs = {k: [] for k in range(3, 10)}
    for j, r in enumerate(roots + manifest()):
        sha = ""
        if r in roots:
            d = np.load(C / (r + ".npz"))
            x, y = d["ctr"]
            p = fits.Header.fromstring(str(d["p"]))
            label = "training"
            sha = digest([d[q] for q in ["s", "q", "t"]])
        else:
            (x, y), p, sc = where(r)
            if not infield(r):
                label = "outside"
            elif r in fields():
                label = "reserve"
                sha = digest(np.load(C / (r + f"-raw{k}.npy")) for k in range(10))
            else:
                k = index(r)
                d = np.load(C / (r + "-short.npz"))
                sha = digest([d[q] for q in ["s", "q", "t"]])
                try:
                    g = other(r)
                    label = "aux"
                    if k in (5, 6, 7) and not (np.abs(g["h"][-1, :2, 1:3]).max() < 150):
                        label = "ring scatter"
                    allobs[k].append((g, label))
                except ValueError as err:
                    if not any(
                        s in str(err)
                        for s in [
                            "partial outer sliver",
                            "No ring centering",
                            "failed inner ring",
                        ]
                    ):
                        raise
                    label = "partial" if "sliver" in str(err) else "ring failed"
        rows.append(
            [
                r,
                label,
                p["FILTER"],
                p["PUPIL"],
                p["NINTS"],
                round(p["EXPSTART"], 9),
                round(x, 2),
                round(y, 2),
                sha,
            ]
        )
        if j % 50 == 0:
            print("inventory", j, flush=True)
    for k, ls in allobs.items():
        pairs = sorted(ls, key=lambda row: row[0]["t"].mean())
        for suffix, z in [
            ("", [g for g, l in pairs if l == "aux"]),
            ("wide", [g for g, l in pairs]),
        ]:
            if suffix and len(z) == len([g for g, l in pairs if l == "aux"]):
                continue
            # Compress each translated score numerator and angular coverage by exposure half.
            p = np.array(
                [[apply(g, rad, n, PHASE[0]) for g in z] for n, rad in zip(RATE, DIST)]
            )
            out[f"aux{k}{suffix}"] = np.stack(
                [a.sum(1) for a in np.array_split(p, 2, axis=1)], axis=1
            ).astype("<f4")
        print(k, len(pairs), flush=True)
    with open(dest / "products.csv", "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow(
            [
                "product",
                "use",
                "filter",
                "pupil",
                "integrations",
                "start_utc_mjd",
                "planet_x",
                "planet_y",
                "science_sha256",
            ]
        )
        w.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write", action="store_true", help="Replace reference derived products"
    )
    base = Path(__file__).resolve().parent
    dest = base if parser.parse_args().write else C / "rebuild"
    dest.mkdir(exist_ok=True, parents=True)
    out = {}
    train(out)
    print("2025 complete", flush=True)
    reserve(out)
    print("2026 complete", flush=True)
    audit(out, dest)
    np.savez_compressed(dest / "observations.npz", **out)
    print("bytes", (dest / "observations.npz").stat().st_size)
    if dest != base:
        assert (dest / "products.csv").read_text() == (
            base / "products.csv"
        ).read_text(), "Check archive inventory / cutout hashes"
        with np.load(base / "observations.npz", allow_pickle=False) as frozen:
            assert set(frozen) == set(out)
            for name, value in out.items():
                np.testing.assert_allclose(
                    value,
                    frozen[name],
                    rtol=2e-5,
                    atol=2e-5,
                    equal_nan=True,
                    err_msg=name,
                )
        print("Rebuilt arrays and product inventory match")


if __name__ == "__main__":
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            message="All-NaN slice encountered|Mean of empty slice|Degrees of freedom <= 0",
        )
        main()
