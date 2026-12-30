"""Hipparcos-2 at the other end of the orbit. Retain the original five fitted terms."""

from pathlib import Path
import io, zipfile, hashlib
import numpy as np, pandas as pd
from calibrate import ROOT, REF, YEAR, plate, phi
from orbit import Fit, gravity, predict, relative

URL = "https://www.cosmos.esa.int/documents/532822/6470227/ResRec_JavaTool_2014.zip/a58ad12e-cffb-f959-0ed5-2ae26899f61a?t=1631109433177&download=true"


def hip(path=None):
    from obtain import C

    if path is None:
        path = C / "hip.zip"
        if not path.exists():
            import requests

            C.mkdir(exist_ok=True, parents=True)
            with requests.get(URL, timeout=240, stream=True) as r:
                r.raise_for_status()
                with path.open("wb") as fp:
                    for chunk in r.iter_content(524288):
                        fp.write(chunk)
    with open(path, "rb") as f:
        assert (
            hashlib.file_digest(f, "sha256").hexdigest()
            == "db850403b396ebfa493a5f457530edfac2c2fab33ad2c8795eb70c0e5a828b59"
        )
    with zipfile.ZipFile(path) as z:
        s = z.read("ResRec_JavaTool_2014/H020/H020591.d").decode().splitlines()
    assert s[6][1:].split()[:5] == ["20591", "20538", "76", "2", "15"]
    df = pd.read_csv(
        io.StringIO("\n".join(s[13:])),
        sep=r"\s+",
        names="rev epoch par east north res err".split(),
    )
    assert len(df) == 76 and (df.err > 0).all()
    df["mjd"] = 51544.5 + YEAR * (df.epoch - 8.75)
    df["angle"] = np.degrees(np.arctan2(df.east, df.north))
    df["al"] = df.res + df.par * 24.62
    return df


def curve(u, signal, parallax=None, full=False):
    x = plate(u)
    if parallax is not None:
        x = x[:, :4]
        signal = signal + u.par.values * parallax
    w = u.err.values
    delta = u.al.values - signal
    b = np.linalg.lstsq(x / w[:, None], delta / w, rcond=None)[0]
    r = (delta - x @ b) / w
    if full:
        return r
    return np.r_[r @ r, np.std(r * w), b[2:]]


def anchor(u):
    # Project 1991.25 Hipparcos-2 origin onto the Gaia epoch tangent plane.
    alpha, delta = np.deg2rad([66.15593379, 33.95988857])
    a0, d0 = np.deg2rad([66.15634966210636, 33.959365022887816])
    east = np.cos(delta) * np.sin(alpha - a0)
    north = np.sin(delta) * np.cos(d0) - np.cos(delta) * np.sin(d0) * np.cos(alpha - a0)
    off = np.rad2deg([east, north]) * 3.6e6
    return u.al.values + phi(u) @ off + (phi(u) @ [56.28, -82.26]) * u.epoch.values


def summary(path=None):
    u = hip(path)
    u["along"] = anchor(u)
    u[["mjd", "angle", "par", "along", "err", "rev"]].to_csv(
        ROOT / "hip.csv", index=False, float_format="%.12g", lineterminator="\n"
    )
