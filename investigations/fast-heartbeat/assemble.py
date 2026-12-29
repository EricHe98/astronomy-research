"""Rebuild reduced evidence from public observations, never used for offline replay."""

from pathlib import Path
import argparse
import hashlib
import numpy as np
from astropy.io import fits
import obtain
from obtain import C, GROUPS, path, digest
import gaia, ground, transfer, waves, spatial, calibrate, locate

DIR = Path(__file__).resolve().parent


def collect_tess(refresh):
    S = sum(GROUPS, [])
    hashes = []
    detectors = []
    sizes = []
    for s in S:
        with fits.open(path(s)) as h:
            hashes.append(digest(h, s))
            r = h[1].header
            detectors.append(
                [
                    r["1CRV5P"] + 8,
                    r["2CRV5P"] + 8,
                    h[0].header["CAMERA"],
                    h[0].header["CCD"],
                ]
            )
            sizes.append(len(h[1].data))
        if refresh:
            for k in ["controls", "fast", "away", "plain", "compare", "hour", "nearby"]:
                p = C / f"{k}-{s}.{'npy' if k=='hour' else 'npz'}"
                p.unlink(missing_ok=True)
    data = dict(sectors=S, hashes=hashes, positions=detectors, nraw=sizes)
    use = [s for s in S if s not in (62, 64, 89)]
    obs = spatial.compute(use, "fast")
    ctrl = spatial.compute(use, "controls")
    for o in obs:
        assert o["sha"] == hashes[S.index(int(o["sector"]))]
    for k in ["xy", "ok", "dt", "n", "weight", "season", "sector"]:
        data[k] = np.stack([o[k] for o in obs])
    data["signals"] = np.stack(
        [np.vstack((o["m"][:2], p["m"])) for o, p in zip(obs, ctrl)]
    )
    data["trough"] = np.array([o["use"] for o in ctrl])
    # Keep the response at the star and every search maximum, not full
    # blank-frequency maps. Archive replay repeats all trial sky searches.
    data["center"] = np.stack(
        [spatial.project_maps([o], calibrate.ZERO, calibrate.ALL)[:, :, 0] for o in obs]
    )
    sweeps = []
    single = []
    for years, omit in [
        ([0, 1], False),
        ([0, 1], True),
        ([2], True),
        ([3], True),
        ([2, 3], True),
    ]:
        spec = [
            o
            for o in obs
            if int(o["season"]) in years
            and (not omit or int(o["sector"]) not in waves.EDGES)
        ]
        bands, together = locate.full(spec, separate=True)
        single.append(bands)
        sweeps.append(together)
    data["individual"] = np.array(single)
    data["maxima"] = np.array(sweeps)
    early = [o for o in obs if o["season"] < 2]
    data["recovery"] = calibrate.injected(early)
    data["early_safe"] = calibrate.injected(
        [o for o in early if int(o["sector"]) not in waves.EDGES]
    )
    for k in ["plain", "away"]:
        data[k] = np.stack(
            [
                np.linalg.norm(
                    spatial.project_maps(
                        spatial.compute(S0, k), calibrate.ZERO, [0, 1]
                    )[:, :, 0],
                    axis=1,
                )
                for S0 in calibrate.OLD
            ]
        )
    d = [transfer.read(s) for s in sum(calibrate.OLD, [])]
    for k in d[0]:
        data["trial_" + k] = np.stack([j[k] for j in d])
    data["hours"] = np.vstack([waves.curve(s) for s in sum(waves.SEASONS, [])])
    return data


def collect_ground():
    ground.retrieve()
    d = ground.compact()
    files = sorted(
        [
            *[C / f"asas-{s}-default.csv" for s in ground.IDS],
            C / f"asas-{ground.ID}-sub.csv",
            C / "15664.dat",
            C / "15785.dat",
            C / "ogle-I_o4.dat",
            C / "ogle-V_o4.dat",
        ]
    )
    d["ground_files"] = np.array([p.name for p in files])
    d["ground_sha"] = np.array(
        [hashlib.sha256(p.read_bytes()).hexdigest() for p in files]
    )
    return d


def compare(p, d):
    with np.load(p) as saved:
        assert set(saved.files) == set(d)
        for k, v in d.items():
            if k == "ground_sha" and not np.array_equal(saved[k], v):
                # A current survey response may have an appended live tail or
                # a different banner. Still compare every retained measurement.
                print("Changed raw responses", saved["ground_files"][saved[k] != v])
                continue
            if np.asarray(v).dtype.kind == "f":
                np.testing.assert_allclose(v, saved[k], atol=1e-6, rtol=1e-6, err_msg=k)
            else:
                np.testing.assert_array_equal(v, saved[k], err_msg=k)


def build(write=False):
    for s in sum(GROUPS, []):
        obtain.get(s)
    for filename, fn in [
        ("light.npz", lambda: {**collect_tess(True), **collect_ground()}),
        ("field.npz", lambda: gaia.pack_stars(*gaia.sample())),
    ]:
        p = DIR / filename
        d = fn()
        if write:
            np.savez_compressed(p, **d)
        compare(p, d)
        print(filename, "verified")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--write", action="store_true", help="replace the reference evidence"
    )
    build(ap.parse_args().write)
