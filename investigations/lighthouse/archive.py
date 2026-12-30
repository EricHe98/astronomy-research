"""Build compact science arrays from downloaded FITS. No downloads during replay."""

from pathlib import Path
import hashlib
import numpy as np
from control import getjet
from obtain import CACHE, SETS, product
from reduce import observations, grids
from field import references
from mos import MOS, mos, files

ROOT = Path(__file__).resolve().parent
PATH = ROOT / "profiles.npz"


def archive():
    a = {}
    sources = []
    for key, ids in SETS.items():
        if key == "edge":
            continue
        sources.extend(product(o, "evt2") for o in ids)
        if key == "control":
            for o in ids:
                a[str(o)] = getjet(o)
            continue
        for rec in observations(key):
            tag = str(int(rec["meta"][0]))
            n = grids(rec)[0]
            assert n.max() < 65536
            a["n" + tag] = n.astype("u2")
            a["e" + tag] = rec["expo"]
            a["meta" + tag] = rec["meta"]
    old = observations("old")
    for key, initial, late in [("A", old[2:3], "discovery"), ("B", old[3:], "reserve")]:
        for k, v in zip(
            ["field", "angles", "rotcounts"], references(initial, observations(late))
        ):
            a[k + key] = v
    for i, pair in enumerate(MOS):
        sources.extend(files(*pair))
        for tag in ["mos", "alltimes"]:
            for prefix, x in zip(["c", "t", "h"], mos(*pair, screen=tag == "mos")):
                a[tag + prefix + str(i)] = x
    a["source"] = np.array([f.name for f in sources])
    a["sha256"] = np.array(
        [hashlib.sha256(f.read_bytes()).hexdigest() for f in sources]
    )
    return a


def read():
    with np.load(PATH, allow_pickle=False) as z:
        a = {k: z[k] for k in z.files}
    groups = {}
    for key, ids in SETS.items():
        if key == "edge":
            continue
        if key == "control":
            groups[key] = [a[str(o)] for o in ids]
        else:
            groups[key] = [
                dict(count=a[f"n{o}"], expo=a[f"e{o}"], meta=a[f"meta{o}"]) for o in ids
            ]
    for key in "AB":
        groups[key] = tuple(a[k + key] for k in ["field", "angles", "rotcounts"])
    for tag in ["mos", "alltimes"]:
        groups[tag] = [
            tuple(a[tag + prefix + str(i)] for prefix in "cth") for i in range(len(MOS))
        ]
    return groups


if __name__ == "__main__":
    import sys

    a = archive()
    if "--write" in sys.argv:
        np.savez_compressed(PATH, **a)
    with np.load(PATH, allow_pickle=False) as z:
        assert set(a) == set(z.files)
        for key, v in a.items():
            if v.dtype.kind == "f":
                np.testing.assert_allclose(v, z[key], rtol=1e-6, atol=1e-5, err_msg=key)
            else:
                np.testing.assert_array_equal(v, z[key], err_msg=key)
    print(len(a["source"]), "source files, including MOS exposure maps, verified")
