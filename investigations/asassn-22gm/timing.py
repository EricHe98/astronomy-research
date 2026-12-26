"""Time the main eclipse of ASASSN-22gm using Gaia DR4 alone.

The five resolved edges are specified by observation identifier, not by
an input period. The period comes from counting cycles between ingresses.
All elapsed seconds refer to the TDB scale at the solar-system barycentre.
"""

import sys
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.time import Time
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parents[2]
CACHE = ROOT / "data/cache/wd-fast/j1956"
if "--offline" not in sys.argv:
    CACHE.mkdir(exist_ok=True, parents=True)


def load_forecast():
    if "--offline" in sys.argv:
        ledger = Path(__file__).with_name("evidence.json")
        return json.loads(ledger.read_text(encoding="utf-8"))["clock"]
    return json.loads((CACHE / "forecast.json").read_text())


ID = "6670750931346599936"
RA, DEC = 299.230125, -48.344549
BASE = 2459000.5
DAY = 86400.0
VISITS = [
    "19449456129095532",
    "22106149821932600",
    "78849218961490173",
    "101521928278258874",
    "99647300821628257",
]


def gaia():
    dest = CACHE / "ccd.csv.gz"
    if not dest.is_file():
        args = dict(
            RETRIEVAL_TYPE="EPOCH_PHOTOMETRY_CCD",
            ID=ID,
            RELEASE="Gaia DR4",
            DATA_STRUCTURE="DATAMODEL_GAIA",
            FORMAT="csv",
            VALID_DATA="false",
        )
        r = requests.post("https://gea.esac.esa.int/data-server/data", data=args, timeout=(30, 300))
        r.raise_for_status()
        assert r.content.startswith(b"solution_id,source_id,transit_id,")
        dest.write_bytes(gzip.compress(r.content))
    print("Gaia CCD SHA256", hashlib.sha256(gzip.decompress(dest.read_bytes())).hexdigest())
    df = pd.read_csv(dest, dtype=str).sort_values("transit_id").set_index("transit_id")
    assert len(df) == 70 and df.index.is_unique and df.source_id.eq(ID).all()

    def arrays(k):
        return np.stack([np.fromstring(v[1:-1].replace("null", "nan"), sep=",") for v in df[k]])

    times = arrays("af_obs_time")
    flux = arrays("af_flux")
    err = arrays("af_flux_error")
    flag = arrays("phot_ccd_proc_flags")[:, 1:10]  # SM, AF1–9, BP, RP
    valid = (times > 1500) & (times < 4000) & np.isfinite(flux + err) & (err > 0)
    t = np.full_like(times, np.nan)
    t[valid] = (Time(2455197.5, times[valid], format="jd", scale="tcb").tdb.jd - BASE) * DAY
    use = valid & np.isin(flag, [0, 128])
    scale = np.nanmedian(np.where(use, flux, np.nan), axis=0)
    return df.index, t, flux / scale, err / scale, use


def segment(q):
    """Fraction of a uniform circle hidden behind a straight opaque edge."""
    z = np.clip(q, -1, 1)
    return 0.5 + (np.arcsin(z) + z * np.sqrt(1 - z * z)) / np.pi


def edges(data, strict=True, floor=0.027):
    ids, t, f, e, good = data
    i = ids.get_indexer(VISITS)
    assert (i >= 0).all()
    x, y = t[i], f[i]
    uncertainty = np.hypot(e[i], floor)
    mid = np.nanmedian(x, 1)
    direction = np.array([1, 1, 1, 1, -1])
    keep = np.isfinite(x + y + uncertainty)
    if strict:
        keep &= good[i]

    def residual(v):
        offsets, half, bottom = v[:5], v[5], v[6]
        dt = direction[:, None] * ((x - mid[:, None]) - offsets[:, None])
        samples = dt[:, :, None] + np.linspace(-2.2, 2.2, 17)
        model = 1 - (1 - bottom) * segment(samples / half).mean(2)
        return ((y - model) / uncertainty)[keep]

    r = least_squares(residual, [0, 2, -12, -10, -17, 16, 0.075], loss="soft_l1", diff_step=1.0e-4)
    assert r.success
    error = np.sqrt(np.diag(np.linalg.inv(r.jac.T @ r.jac)))
    return mid + r.x[:5], error[:5], r.x[5], r.x[6]


def counts(t, tolerance=12.0):
    # Use the two outer ingresses as anchors. Enumerate integer cycles
    # from five minutes to a day and include the observed rising edge.
    dt = t - t[0]
    n = np.arange(1 + int(dt[3] / DAY), 1 + int(dt[3] / 300))
    period = dt[3] / n
    residual = dt[1:3, None] - np.rint(dt[1:3, None] / period) * period
    m = np.max(abs(residual), axis=0) < tolerance
    trial = pd.DataFrame(
        dict(
            cycles=n[m],
            period=period[m],
            err1=residual[0, m],
            err2=residual[1, m],
            width=dt[4] % period[m],
        )
    )
    trial["rms2"] = np.hypot(trial.err1, trial.err2)
    return trial.sort_values("rms2")


def clock(edge, p):
    t, err, half, bottom = edge
    cycles = np.rint((t[:4] - t[0]) / p)
    # Include a two second timing floor. Delta method errors below are
    # conditional on the cycle count and constant period.
    se = np.hypot(err, 2.0)
    a = np.c_[np.ones(4), cycles]
    cov = np.linalg.inv(a.T @ (a / se[:4, None] ** 2))
    b = cov @ (a.T @ ((t[:4] - t[0]) / se[:4] ** 2))
    start, period = b + [t[0], 0.0]
    er = np.sqrt(cov[1, 1])
    end_cycle = int(np.rint((t[4] - start) / period))
    width = (t[4] - start) - end_cycle * period
    t0 = start + width / 2
    return dict(
        t0=t0,
        epoch_bjd=BASE + t0 / DAY,
        period=period,
        err=er,
        width=width,
        half=half,
        depth=1 - bottom,
        n=cycles.astype(int).tolist(),
        residual=(t[:4] - start - cycles * period).tolist(),
    )


def phase(t, m):
    return (t - m["t0"] + 0.5 * m["period"]) % m["period"] - 0.5 * m["period"]


def prediction(times, exposure, m):
    # Time integral over a rectangular integration, including cases
    # with a frame crossing the phase boundary.
    dt = phase(np.asarray(times), m)
    h = m["half"]
    half_exposure = np.maximum(0.001, np.asarray(exposure) / 2)

    def integral(x):
        z = x / h
        return h * (z * segment(z) + 2 / (3 * np.pi) * np.maximum(0, 1 - z * z) ** 1.5)

    def window(t):
        return integral(t + m["width"] / 2) - integral(t - m["width"] / 2)

    total = np.zeros_like(dt)
    for k in range(-1, 2):
        center = dt + k * m["period"]
        total += window(center + half_exposure) - window(center - half_exposure)
    return m["depth"] * total / (2 * half_exposure)


def solve():
    data = gaia()
    result = edges(data)
    t = result[0]
    trials = counts(t)
    trials.to_csv(CACHE / "cycles.csv", index=False)
    # For a deep eclipse the egress must follow the ingress, and
    # the system must return to normal outside those five visits.
    plausible = trials[(trials.width > 25) & (trials.width < 0.15 * trials.period)]
    ids, times, f, _, good = data
    other = ~ids.isin(VISITS)
    rows = []
    for a in plausible.itertuples():
        m = clock(result, a.period)
        drop = prediction(times, 4.42, m)
        bad = np.any(good & (drop > 0.45) & (f > 0.84), axis=1) & other
        rows.append(
            dict(
                count=a.cycles,
                p=m["period"],
                width=m["width"],
                rms2=a.rms2,
                contradictions=bad.sum(),
            )
        )
    tbl = pd.DataFrame(rows)
    print("tested, physical subset", len(trials), len(plausible))
    print(tbl.head(6).round(5).to_string(index=False))
    tbl.to_csv(CACHE / "rivals.csv", index=False)
    remaining = tbl.loc[tbl.contradictions.eq(0), "p"]
    assert len(remaining) == 1, "Recheck cycle-count ambiguity"
    p = remaining.item()
    best = clock(result, p)
    print("alternative fits (period, width, ingress time)")
    for strict, floor in [(True, 0.015), (True, 0.05), (False, 0.027)]:
        d = clock(edges(data, strict, floor), p)
        print(d["period"], d["width"], 2 * d["half"])
    print(json.dumps(best, indent=2))
    return best


if __name__ == "__main__":
    m = solve()
    dest = CACHE / "forecast.json"
    buf = json.dumps(m, indent=2, sort_keys=True)
    if dest.exists():
        assert dest.read_text() == buf
    dest.write_text(buf)
    print("forecast", hashlib.sha256(buf.encode()).hexdigest())
