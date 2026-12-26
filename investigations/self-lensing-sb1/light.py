"""Archive light curves. Read one frozen partition at a time."""

import hashlib
import json
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits
from orbits import HERE, TIC, P

F = P / "light"
F.mkdir(exist_ok=True)
SESSION = threading.local()


def paths(tic, sec):
    t = f"{tic:016d}"
    s = f"s{sec:04d}"
    path = "/".join(t[i : i + 4] for i in range(0, 16, 4))
    return {
        "spoc": f"tess-spoc/{s}/target/{path}/hlsp_tess-spoc_tess_phot_{t}-{s}_tess_v1_lc.fits",
        "qlp": f"qlp/{s}/{path}/hlsp_qlp_tess_ffi_{s}-{t}_tess_v01_llc.fits",
    }


def readcurve(f, tic, sec, kind):
    with fits.open(f, memmap=False) as hd:
        h = hd[0].header
        assert int(h["TICID"]) == tic and int(h["SECTOR"]) == sec
        tab = hd[1].data
        key = (
            "PDCSAP_FLUX"
            if kind == "spoc"
            else next(k for k in ("KSPSAP_FLUX", "DET_FLUX", "SYS_RM_FLUX") if k in tab.names)
        )
        dt = float(hd[1].header.get("TIMEDEL", np.nanmedian(np.diff(tab["TIME"].astype(float)))))
        t = tab["TIME"].astype("<f8")
        y = tab[key].astype("<f8")
        q = tab["QUALITY"].astype("<i8")
        assert 0.0005 < dt < 0.025 and np.nanmedian(t) > 1200
        digest0 = hashlib.sha256(f"{tic}|{sec}|{key}|{dt:.12g}|".encode())
        for a in (t, y, q):
            if a.dtype.kind == "f":
                a[np.isnan(a)] = np.nan
            digest0.update(str(a.shape).encode())
            digest0.update(a.tobytes())
        ok = (q == 0) & np.isfinite(t + y) & (y > 0)
        assert np.all(np.diff(t[ok]) > 0)
        return (
            t[ok],
            y[ok],
            dt,
            dict(
                tic=tic,
                sector=sec,
                kind=kind,
                key=key,
                science=digest0.hexdigest(),
                n=int(ok.sum()),
                total=len(t),
                dt=dt,
            ),
        )


def fetch(tic, sec, required=None):
    if not hasattr(SESSION, "s"):
        SESSION.s = requests.Session()
    errors = []
    for kind, uri in paths(tic, sec).items():
        if required and kind != required:
            continue
        if not required and kind == "spoc" and sec > 86 and sec != 1751:
            continue
        if not required and kind == "qlp" and sec > 104:
            continue
        f = F / Path(uri).name
        absent = f.with_suffix(".absent")
        if f.exists():
            return readcurve(f, tic, sec, kind)
        if absent.exists() and not required:
            continue
        hard = 0
        for u in (
            "https://archive.stsci.edu/hlsps/" + uri,
            "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/" + uri,
        ):
            try:
                r = SESSION.s.get(u, timeout=(12, 50))
                if r.status_code in (404, 410):
                    hard += 1
                if not r.ok or not r.content.startswith(b"SIMPLE"):
                    errors.append((kind, r.status_code, r.content[:50].decode("ascii", "replace")))
                    continue
                tmp = f.with_suffix(".part")
                tmp.write_bytes(r.content)
                data = readcurve(tmp, tic, sec, kind)
                tmp.replace(f)
                return data
            except requests.RequestException as err:
                errors.append((kind, str(err)[:85]))
        if hard == 2:
            absent.touch()
    raise OSError(f"{tic}/{sec} unavailable {errors}")


def get_control(which):
    plan = json.loads((P / "plan.json").read_text())
    if which == "V":
        assert (HERE / "forecast.json").exists(), "Commit the discovery predictions first"
    targets = [
        (tic, s)
        for sid, tic in TIC.items()
        for s in sorted({s for s, k, part in plan[str(sid)]["events"] if part == which})
    ]

    def one(pair):
        try:
            t, y, dt, meta = fetch(*pair)
            print(pair, meta["kind"], meta["key"], len(t), round(dt * 1440, 2), flush=True)
        except Exception as e:
            print(pair, type(e).__name__, str(e)[:170], flush=True)

    with ThreadPoolExecutor(5) as ex:
        list(ex.map(one, targets))


if __name__ == "__main__":
    import sys

    get_control(sys.argv[1])
