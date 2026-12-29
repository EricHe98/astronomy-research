"""Apparent relative geometry in the ICRF. Horizons light-time vectors as seen from JWST."""

from obtain import C
from astropy.time import Time
from pathlib import Path
import numpy as np
import requests, io, time
from functools import lru_cache

AU = 149597870.7
DAY = 86400
LIGHT = 299792.458
RAD = 206264.806247
POLE = np.deg2rad([257.311, -15.175])


def unit(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def xyz(ra, dec):
    return np.stack(
        [np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], axis=-1
    )


def plane(pole=POLE):
    normal = -xyz(*pole)
    line = unit(np.cross([0.0, 0.0, 1.0], normal))
    return np.column_stack([line, np.cross(normal, line)])


def sky(u):
    z = unit(u)
    east = unit(np.cross([0.0, 0.0, 1.0], z))
    return np.stack([east, np.cross(z, east)], axis=-2)


def offset(u, s):
    return (
        (sky(u) @ (s - u)[..., None])[..., 0]
        * RAD
        / (s * unit(u)).sum(-1, keepdims=True)
    )


def download(code, start, stop, step=2):
    q = dict(
        format="text",
        COMMAND=str(code),
        OBJ_DATA="YES",
        MAKE_EPHEM="YES",
        EPHEM_TYPE="VECTORS",
        VEC_TABLE=2,
        REF_PLANE="FRAME",
        REF_SYSTEM="ICRF",
        VEC_CORR="LT",
        CENTER="@-170",
        OUT_UNITS="KM-S",
        CSV_FORMAT="YES",
        START_TIME=f"JD{2400000.5+start:.6f}",
        STOP_TIME=f"JD{2400000.5+stop:.6f}",
        STEP_SIZE=f"'{step} m'",
    )
    r = requests.get("https://ssd.jpl.nasa.gov/api/horizons.api", params=q, timeout=60)
    r.raise_for_status()
    if "$$SOE" not in r.text:
        raise ValueError(r.text[:1500])
    return r.text


RUNS = [(60708.03, 60708.47), (60955.27, 60955.55)]
ANCHORS = [709, 710, 711, 712, 713, 714, 715]
BENCH = [706, 707, 708]


def path(run, code):
    return C / f"jpl{run}-{code}.txt"


def ephem(controls=False):
    for i, (a, b) in enumerate(RUNS):
        for code in (BENCH if controls else [799, 75052] + ANCHORS):
            f = path(i, code)
            if f.exists():
                continue
            for attempt in range(4):
                try:
                    s = download(code, a, b)
                    assert (
                        f"({code})" in s[:3500]
                        and "(-170)" in s
                        and "LT CORRECTED" in s
                    )
                    f.write_text(s, encoding="utf8")
                    print(i, code, len(s), flush=True)
                    break
                except Exception as ex:
                    print(code, repr(ex)[:160], flush=True)
                    if attempt == 3:
                        raise
                    time.sleep(3 * (1 + attempt))
            time.sleep(0.6)


@lru_cache(None)
def interp(run, code):
    from scipy.interpolate import CubicSpline

    s = path(run, code).read_text().split("$$SOE")[1].split("$$EOE")[0]
    a = np.loadtxt(io.StringIO(s), delimiter=",", usecols=(0, 2, 3, 4))
    return CubicSpline(a[:, 0] - 2400000.5, a[:, 1:], extrapolate=False)


def position(run, code, t):
    a = interp(run, code)(t)
    assert np.isfinite(a).all()
    return a


def geometry(run, t):
    u = position(run, 799, t)
    dist = np.linalg.norm(u, axis=-1)
    return t - dist / (DAY * LIGHT), dist, sky(u) @ plane()


def known(run, t, code):
    a = position(run, 799, t)
    return offset(a, position(run, code, t))


if __name__ == "__main__":
    C.mkdir(parents=True, exist_ok=True)
    ephem()
    ephem(True)
