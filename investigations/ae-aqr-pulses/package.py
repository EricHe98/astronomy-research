"""Build small, replayable arrays. Download only on explicit invocation."""

from obtain import DATA, tess
import numpy as np, hashlib


def digest(arrays):
    h = hashlib.sha256()
    for key in sorted(arrays):
        a = arrays[key]
        h.update(str((key, a.dtype.str, a.shape)).encode("ascii"))
        h.update(a.tobytes())
    return h.hexdigest()


def assemble():
    import uv, missions

    DATA.mkdir(parents=True, exist_ok=True)
    uv.retrieve()
    arrays = dict(
        hst=uv.extract(),
        broad=uv.zero(),
        swift=missions.extract_swift(),
        om=missions.positions(),
    )
    for name, part in [("dq", "all"), ("ar", "all"), ("ae", "train"), ("ae", "test")]:
        src = tess(name, part)
        prefix = part if name == "ae" else name
        for k in ("tybn" if name == "ae" else "ty"):
            arrays[prefix + "_" + k] = src[k]
    return arrays


if __name__ == "__main__":
    path = DATA / "series.npz"
    d = assemble()
    np.savez_compressed(path, **d)
    print(path, digest(d))
