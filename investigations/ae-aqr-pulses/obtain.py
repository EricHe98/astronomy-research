"""Public SPOC 20 s acquisition. Stage choices do not read reserved flux on training."""

from pathlib import Path
import hashlib, time
import numpy as np

DATA = Path(__file__).resolve().parents[2] / "data/cache/ae"
S3 = "https://stpubdata.s3.amazonaws.com/"
ROSTER = {
    "dq": (332624864, 74, "2024003055635", 269),
    "ar": (50098516, 91, "2025099153000", 288),
    "ae": (248138854, 81, "2024196212429", 276),
}


def pull(f, url):
    import requests

    DATA.mkdir(parents=True, exist_ok=True)
    if not (DATA / f).exists():
        for j in range(4):
            try:
                r = requests.get(
                    (
                        url
                        if j % 2 == 0
                        else "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/"
                        + f
                    ),
                    timeout=85,
                )
                r.raise_for_status()
                assert r.content.startswith(b"SIMPLE")
                (DATA / f).write_bytes(r.content)
                break
            except Exception:
                if j == 3:
                    raise
                time.sleep(2 + j)
    return DATA / f


def tess(name, stage="all"):
    from astropy.io import fits

    tic, s, stamp, code = ROSTER[name]
    t = f"{tic:016d}"
    f = f"tess{stamp}-s{s:04d}-{t}-{code:04d}-a_fast-lc.fits"
    url = (
        S3
        + f"tess/public/tid/s{s:04d}/"
        + "/".join(t[j : j + 4] for j in range(0, 16, 4))
        + "/"
        + f
    )
    p = pull(f, url)
    with fits.open(p) as h:
        a = h[1].header
        b = h[0].header
        d = h[1].data
        assert (
            b["TICID"] == tic
            and b["SECTOR"] == s
            and a["BJDREFI"] == 2457000
            and a["TIMESYS"] == "TDB"
        )
        assert abs(a["TIMEDEL"] * 86400 - 20) < 0.001
        valid = np.isfinite(d["TIME"])
        t = d["TIME"]
        mid = (t[valid].min() + t[valid].max()) / 2
        sub = valid & ({"train": t < mid, "test": t >= mid, "all": valid}[stage])
        sub &= d["QUALITY"] == 0
        keys = ["TIME", "SAP_FLUX", "SAP_FLUX_ERR", "SAP_BKG", "TIMECORR", "CADENCENO"]
        rows = [
            d[k][sub].astype(dtype)
            for k, dtype in zip(keys, ["f8", "f4", "f4", "f4", "f4", "i4"])
        ]
        rows[0] += 56999.5
        ok = np.all(np.isfinite(rows[:3]), axis=0) & (rows[2] > 0)
        print(
            name,
            stage,
            len(t),
            mid + 56999.5,
            ok.sum(),
            [
                (k, a.get(k))
                for k in [
                    "CROWDSAP",
                    "FRAMETIM",
                    "INT_TIME",
                    "NUM_FRM",
                    "DEADC",
                    "CRMITEN",
                ]
            ],
            hashlib.sha256(p.read_bytes()).hexdigest(),
        )
        return {k: v[ok] for k, v in zip("tyebcn", rows)}


if __name__ == "__main__":
    import sys

    stage = sys.argv[1]
    for name in (["ar", "dq"] if stage == "controls" else ["ae"]):
        data = tess(name, "all" if stage == "controls" else stage)
        np.savez_compressed(DATA / (name + "-" + stage + ".npz"), **data)
