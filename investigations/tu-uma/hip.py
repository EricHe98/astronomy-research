"""Reconstruct Hipparcos-2 motion relative to the same tangent point as Gaia."""

import io, zipfile, hashlib
import numpy as np, pandas as pd
from sky import YEAR, ROOT

URL = "https://www.cosmos.esa.int/documents/532822/6470227/ResRec_JavaTool_2014.zip/a58ad12e-cffb-f959-0ed5-2ae26899f61a?t=1631109433177&download=true"


def scans(hip, d, path=None):
    from obtain import C

    if path is None:
        path = C / "hip.zip"
        if not path.exists():
            import requests

            C.mkdir(exist_ok=True, parents=True)
            with requests.get(URL, timeout=(30, 300), stream=True) as r:
                r.raise_for_status()
                with path.open("wb") as f:
                    for b in r.iter_content(524288):
                        f.write(b)
    with open(path, "rb") as fp:
        assert (
            hashlib.file_digest(fp, "sha256").hexdigest()
            == "db850403b396ebfa493a5f457530edfac2c2fab33ad2c8795eb70c0e5a828b59"
        )
    with zipfile.ZipFile(path) as z:
        a = (
            z.read(f"ResRec_JavaTool_2014/H{hip//1000:03d}/H{hip:06d}.d")
            .decode()
            .splitlines()
        )
    meta = a[6][1:].split()
    assert int(meta[0]) == hip
    print("Hipparcos", meta, a[10][:85])
    s = pd.read_csv(
        io.StringIO("\n".join(a[13:])),
        sep=r"\s+",
        names="rev age par east north res err".split(),
    )
    assert len(s) == int(meta[2])
    alpha, delta, plx, me, mn = map(float, a[10][1:].split()[:5])
    ra, dec = np.deg2rad([alpha, delta])
    x, y = np.deg2rad(d[["ra0", "dec0"]].iloc[0].values)
    east = np.cos(dec) * np.sin(ra - x)
    north = np.sin(dec) * np.cos(y) - np.cos(dec) * np.sin(y) * np.cos(ra - x)
    dra, ddec = np.degrees([east, north]) * 3.6e6
    # Rotation of the local tangent frame over several arcseconds.
    u = (ra - x) * np.sin(y)
    e = s.east - u * s.north
    n = s.north + u * s.east
    length = np.hypot(e, n)
    s["angle"] = np.rad2deg(np.arctan2(e, n))
    s["mjd"] = 51544.5 + YEAR * (s.age - 8.75)
    s["al"] = (
        s.res
        + s.par * plx
        + (s.age * (me * s.east + mn * s.north) + dra * e + ddec * n) / length
    )
    s["accepted"] = s.err > 0
    return s[["rev", "mjd", "par", "angle", "al", "err", "accepted"]]
