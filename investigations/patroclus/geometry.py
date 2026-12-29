"""Relative astrometry from Horizons. Do not use the absolute positions of either component as observed astrometry."""

from archive import C, roster
import hashlib, requests, time
import numpy as np


def query(code, jd, center="500@399", q="1,20", typ="OBSERVER"):
    out = []
    for i in range(0, len(jd), 45):
        block = jd[i : i + 45]
        opt = {
            "format": "json",
            "COMMAND": f"'{code}'",
            "CENTER": f"'{center}'",
            "EPHEM_TYPE": f"'{typ}'",
            "CSV_FORMAT": "'YES'",
            "TLIST": "'" + " ".join(f"{x:.9f}" for x in block) + "'",
        }
        if typ == "OBSERVER":
            opt.update(
                QUANTITIES=f"'{q}'",
                ANG_FORMAT="'DEG'",
                EXTRA_PREC="'YES'",
                CAL_FORMAT="'JD'",
            )
        else:
            opt.update(
                VEC_CORR="'NONE'",
                VEC_TABLE="'2'",
                REF_PLANE="'FRAME'",
                OUT_UNITS="'AU-D'",
            )
        p = C / ("geom" + hashlib.sha256(repr(opt).encode()).hexdigest()[:18] + ".txt")
        if not p.exists():
            C.mkdir(parents=True, exist_ok=True)
            for k in range(5):
                try:
                    resp = requests.get(
                        "https://ssd.jpl.nasa.gov/api/horizons.api",
                        params=opt,
                        timeout=80,
                    )
                    resp.raise_for_status()
                    s = resp.json()["result"]
                    if "$$SOE" not in s:
                        raise ValueError(s[:300] + s[-150:])
                    p.write_text(s, encoding="utf8")
                    break
                except Exception:
                    if k == 4:
                        raise
                    time.sleep(3 + k * 3)
        s = p.read_text(encoding="utf8")
        tab = [
            row.strip().split(",")
            for row in s.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
        ]
        np.testing.assert_allclose(
            np.array([z[0] for z in tab], float), block, atol=1e-6, rtol=0
        )
        out.extend([r[3:-1] if typ == "OBSERVER" else r[2:8] for r in tab])
    return np.array(out, float)


def relative(jd):
    a = query(920000617, jd)
    b = query(120000617, jd)
    xy = (b[:, :2] - a[:, :2]) * 3600000
    xy[:, 0] *= np.cos(np.deg2rad(a[:, 1]))
    return xy


def hst():
    h = np.array(
        [(float(r["start"]) + float(r["end"])) * 0.5 + 2400000.5 for r in roster()]
    )
    v = relative(h)
    np.savetxt(C / "hst-pred.txt", v, fmt="%.7f")


if __name__ == "__main__":
    hst()
