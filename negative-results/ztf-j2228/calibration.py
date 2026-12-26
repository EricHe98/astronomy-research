"""Re-run the blind discovery filter on seven references and this target."""

import json
import time

import numpy as np
import pandas as pd
import requests
from archive import DEC, RA, ZTF, J
from astropy.constants import GM_sun, R_sun
from astropy.constants import c as light
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from clock import flux
from scipy.fft import next_fast_len, rfft
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, minimize_scalar

# Identifier groups are in order of increasing distance from the expected
# position. Frequency labels are kept out of light-curve construction.
BENCH = [
    (
        81.54341579131625,
        59.579254985658196,
        [1815210100012162, 1815110100008385, 812104100004446, 812204100016770],
    ),
    (
        350.0851884064958,
        37.84184859474111,
        [1733209300000087, 734201200010071, 1733109300000021, 734101200006089],
    ),
    (
        100.07787948791025,
        17.645841434457026,
        [564208400008746, 1559115300009555, 564108400006035, 1559215300028223],
    ),
    (
        322.73628554818566,
        44.34622858627489,
        [1769210300043490, 769202300029846, 1769110300036244, 769102300025008],
    ),
    (
        83.38358813544933,
        2.153209118708061,
        [1452109200006655, 458202100006476, 458102100004008, 1452209200022296],
    ),
    (
        296.5161975744959,
        32.053627152886335,
        [686207300103025, 1684116400066374, 1684216400105378, 686107300057999],
    ),
    (
        313.8165700176482,
        46.85177154629832,
        [1768214300052132, 768106100030904, 768206100064962, 1768114300058126],
    ),
    (RA, DEC, ZTF),
]
URL = "https://db.ztf.snad.space/api/v3/data/dr24/oid/full/json"


def load_series():
    curves = {}
    ids = sorted({oid for _, _, values in BENCH for oid in values})
    for n in range(0, len(ids), 24):
        batch = ids[n : n + 24]
        path = J / f"control_{n}.json"
        if not path.exists():
            for rep in range(5):
                try:
                    r = requests.get(
                        URL, params=[("oid", str(k)) for k in batch], timeout=(15, 100)
                    )
                    r.raise_for_status()
                    assert set(map(int, r.json())) == set(batch)
                    path.write_bytes(r.content)
                    break
                except (requests.RequestException, AssertionError, ValueError):
                    if rep == 4:
                        raise
                    time.sleep(5 * 2**rep)
        curves.update(json.loads(path.read_bytes()))
    assert set(map(int, curves)) == set(ids)
    for ra, dec, oids in BENCH:
        rows = []
        for rank, oid in enumerate(oids):
            for v in curves[str(oid)]["lc"]:
                rows.append([v["mjd"], v["mag"], v["magerr"], rank, oid])
        d = pd.DataFrame(rows, columns=["h", "mag", "err", "rank", "oid"])
        d[["mag", "err"]] = d[["mag", "err"]].astype("f4")
        d = d[d.mag.between(11, 25) & d.err.between(0.001, 0.35) & d.h.between(58000, 61100)]
        d = d.sort_values("h").copy()
        d["visit"] = (d.h.diff().fillna(1) > 0.00003).cumsum()
        d = d.sort_values(["rank", "err", "oid"]).drop_duplicates("visit")
        d = d[d.groupby("oid").oid.transform("size") >= 12].sort_values("h")
        h = Time(d.h.to_numpy(float), format="mjd", scale="utc").tdb
        a, b = np.deg2rad([ra, dec])
        u = np.array([np.cos(a) * np.cos(b), np.sin(a) * np.cos(b), np.sin(b)])
        t = h.mjd - 59000 + u @ (get_body_barycentric("sun", h).xyz / light).to_value("day")
        # Weight per series. The fourth row (filter) is unused by the
        # blind search and is populated only in the later timing analysis.
        yield np.array([t, d.mag, d.err, np.zeros(len(t)), d.groupby("oid").ngroup()], float)


def power(t, y, span, maxfreq):
    """Cubic B-spline gridding with analytical deconvolution. Times in days."""
    n = next_fast_len(int(np.ceil(span * maxfreq * 4)), real=True)
    h = np.zeros(n, np.float32)
    u = np.remainder(t / float(span), 1.0) * n
    j = np.floor(u).astype(np.int64)
    d = u - j
    for i, b in enumerate(
        [(1 - d) ** 3, 4 - 6 * d**2 + 3 * d**3, 4 - 6 * (1 - d) ** 2 + 3 * (1 - d) ** 3, d**3]
    ):
        np.add.at(h, (j + i - 1) % n, y * b / 6.0)
    end = int(np.ceil(span * maxfreq)) + 1
    ft = rfft(h, overwrite_x=True)[:end]
    out = np.empty(end, np.float32)
    for a in range(0, len(out), 200000):
        b = min(len(out), a + 200000)
        out[a:b] = abs(ft[a:b]) ** 2 / np.sinc(np.arange(a, b) / n) ** 8 / np.dot(y, y)
    return out


def metric(t, year, y, w, peak, clock, grid):
    z = y * w * w

    def obj(f):
        return -(abs(z @ np.exp(2j * np.pi * t * f)) ** 2)

    f = minimize_scalar(
        obj,
        bounds=(peak - 0.7 / grid, peak + 0.7 / grid),
        method="bounded",
        options={"xatol": 1.0e-9},
    ).x
    score = -obj(f) / (z @ z)
    v = np.exp(1j * np.pi * f * t[:, None] * np.arange(1, 5))
    x = np.column_stack((np.ones(len(t)), v.real, v.imag))
    b = np.linalg.lstsq(w[:, None] * x, w * y, rcond=None)[0]
    model = x @ b
    residual = y - model
    # Evaluate a fixed phase after deleting the strongest year.
    # Not independent, since every year helped choose that phase.
    primary = v[:, 1].real * b[2] + v[:, 1].imag * b[6]
    cross = primary * (residual + primary) * w * w
    mask = year - year.min()
    gain = primary * (residual + 0.5 * primary) * w * w
    q = np.bincount(mask, weights=gain)
    leave = q.sum() - q.max()
    pos = np.sum(q > 1.0)
    leave_fraction = (cross.sum() - np.bincount(mask, weights=cross).max()) / max(
        cross.sum(), 1e-12
    )
    keep = score >= 24 and leave >= 8 and pos >= 2 and leave_fraction > 0.18
    row = dict(
        f=f,
        wave=1440 / f,
        score=score,
        grid=clock,
        leave=leave,
        left=leave_fraction,
        support=pos,
        keep=keep,
    )
    for h in range(1, 5):
        cols = [h, h + 4]
        comp = x[:, cols] @ b[cols]
        signal = comp + residual
        test = w * w * signal
        p = abs(test @ v[:, h - 1]) ** 2 / max(test @ test, 1e-16)
        q = np.bincount(mask, weights=w * w * comp * (residual + 0.5 * comp))
        row.update(
            {
                f"amp{h}": np.linalg.norm(b[cols]),
                f"angle{h}": np.arctan2(b[h + 4], b[h]),
                f"strength{h}": p,
                f"leave{h}": q.sum() - q.max(),
            }
        )
    odd = max([row[f"strength{h}"] for h in [1, 3] if row[f"leave{h}"] >= 4] + [0.0])
    even = row["strength4"] if row["leave4"] >= 4 else 0.0
    row.update(odd=odd, even=even, shape_ok=keep and (odd >= 9 or even >= 11))
    return row


def search(a):
    n = a.shape[1]
    result = dict(n=n, usable=False, selected=False, structured=False)
    if n < 100:
        return result, []
    t = a[0]
    span = np.ptp(t)
    if span < 365:
        return result, []
    mid = (t[0] + t[-1]) * 0.5
    t = t - mid
    year, y, w = flux(a)
    z = y * w * w
    if z @ z <= 0 or len(np.unique(year)) < 2:
        return result, []
    result.update(
        mid=mid,
        span=span,
        usable=True,
        years=len(np.unique(year)),
        n_eff=(w @ w) ** 2 / np.sum(w**4),
    )
    # 8 to 60 min waves, 16 to 120 min orbits if due to tides.
    grid = 2.6 * span
    p = power(t, z, grid, 180.01)
    idx = np.flatnonzero(p > 16.5)
    idx = idx[(idx >= 24 * grid) & (idx <= 180 * grid)]
    idx = idx[(p[idx] >= p[idx - 1]) & (p[idx] > p[idx + 1])]
    rows = []
    for k in idx[np.argsort(-p[idx])]:
        if any(abs(r["f"] - k / grid) * span < 0.75 for r in rows):
            continue
        rows.append(metric(t, year, y, w, k / grid, float(p[k]), grid))
        if len(rows) >= 12:
            break
    rows.sort(key=lambda r: -r["score"])
    result.update(
        selected=any(v["keep"] for v in rows), structured=any(v["shape_ok"] for v in rows)
    )
    return result, rows


def scramble(a, tag):
    rng = np.random.default_rng([int(tag, 16), 49216])
    b = a.copy()
    # Preserve the exact membership of a night even at the edges of a season.
    t = a[0]
    n, g = np.unique(np.floor(t - 0.8), return_inverse=True)
    u = t - 0.8 - n[g]
    lo = np.ones(len(n))
    hi = np.zeros(len(n))
    np.minimum.at(lo, g, u)
    np.maximum.at(hi, g, u)
    b[0] += rng.uniform(np.maximum(-0.20, -lo + 0.000001), np.minimum(0.20, 1 - hi - 0.000001))[g]
    assert np.array_equal(np.floor(t - 0.8), np.floor(b[0] - 0.8))
    return b


c = light.value
GM = GM_sun.value
RS = R_sun.value


def roche(q, fill, n=1650):
    # In a corotating frame, stellar centres lie at 0 and 1 and
    # the rotation axis passes through the centre of mass.
    x1 = brentq(lambda x: -1 / x**2 + q / (1 - x) ** 2 + (1 + q) * x - q, 0.002, 0.998)
    nose = fill * x1

    def level(r, x, y):
        return 1 / r + q / np.sqrt(1 - 2 * x + r * r) + 0.5 * (1 + q) * (x * x + y * y) - q * x

    target = level(nose, nose, 0.0)
    j = np.arange(n) + 0.5
    z = 2 * j / n - 1.0
    phi = np.pi * (3 - np.sqrt(5)) * j
    sky = np.sqrt(1 - z * z)
    u = np.stack([sky * np.cos(phi), sky * np.sin(phi), z], axis=1)
    r = np.full(n, nose * 0.40)
    for i in range(14):
        xyz = u * r[:, None]
        x, y, _ = xyz.T
        gravity = -xyz / r[:, None] ** 3
        gravity -= q * (xyz - [1.0, 0.0, 0.0]) / (1 - 2 * x + r * r)[:, None] ** 1.5
        gravity[:, :2] += (1 + q) * xyz[:, :2] - [q, 0.0]
        dr = (level(r, x, y) - target) / np.sum(u * gravity, axis=1)
        if np.max(abs(dr)) < 1.0e-10:
            break
        r -= dr
    else:
        raise RuntimeError("surface failed to close")
    assert r.min() > 0 and r.max() < x1
    g = np.linalg.norm(gravity, axis=1)
    normal = -gravity / g[:, None]
    area = r * r / np.sum(u * normal, axis=1)
    assert np.all(area > 0)
    return normal, area, g, np.cbrt(np.mean(r**3))


def draw(rng, lo, hi, t, dt=120.0):
    p = 60 * np.exp(rng.uniform(np.log(lo), np.log(hi)))
    m1 = rng.uniform(0.20, 0.62)
    m2 = rng.uniform(0.40, 1.20)
    q = m2 / m1
    a = (GM * (m1 + m2) * (p / (2 * np.pi)) ** 2) ** (1 / 3)
    inclination = np.arccos(rng.uniform(0, 1))
    fill = rng.uniform(0.52, 0.975)
    normal, area, g, rv = roche(q, fill)
    v = 2 * np.pi * a / p * q / (1 + q) * np.sin(inclination)
    temp = rng.uniform(22000, 44000)
    x = 1.438777e7 / 790 / temp
    local_x = x * (g / np.median(g)) ** (-0.25)
    intensity = 1.0 / np.expm1(local_x)
    limb = rng.uniform(0.12, 0.42)
    phi = np.linspace(0, 1, 129)
    angle = 2 * np.pi * phi
    # The observer moves clockwise in the rotating frame. Dotting
    # the primary velocity along negative y with this ray gives +v sin.
    ray = np.vstack(
        [
            np.sin(inclination) * np.cos(angle),
            -np.sin(inclination) * np.sin(angle),
            np.full(len(angle), np.cos(inclination)),
        ]
    )
    mu = np.maximum(0.0, normal @ ray)
    flux = (area * intensity) @ (mu * (1 - limb + limb * mu))
    flux *= 1 + v / c * x / (-np.expm1(-x)) * np.sin(angle)
    flux[-1] = flux[0]
    flux /= np.mean(flux[:-1])
    curve = CubicSpline(phi, flux - 1, bc_type="periodic")
    phase = (t - np.median(t)) * 86400 / p + rng.uniform()
    dilution = rng.uniform(0.35, 1.0)
    # Integrate a finite exposure using the primitive of the periodic spline.
    x0 = phase - dt * 0.5 / p
    x1 = phase + dt * 0.5 / p
    prim = curve.antiderivative()
    y = prim(x1 % 1) - prim(x0 % 1) + (np.floor(x1) - np.floor(x0)) * prim(1.0)
    y *= dilution * p / dt
    return y, dict(
        period=p / 60,
        m1=m1,
        m2=m2,
        radius=a * rv / RS,
        fill=fill,
        inclination=np.rad2deg(inclination),
        velocity=v / 1000,
        dilution=dilution,
        amplitude=np.ptp(y) / 2 if len(y) else 0,
    )


def run():
    curves = list(load_series())
    tests = []
    for j, a in enumerate(curves):
        tag = f"{j + 1:016x}"
        shifted = scramble(a, tag)
        tests.extend([(j, "observed", a, None), (j, "shifted", shifted, None)])
        for lo, hi in [(16, 30), (30, 45), (45, 60)]:
            mock = shifted.copy()
            delta, truth = draw(np.random.default_rng([109210, j, lo]), lo, hi, mock[0], 30.0)
            mock[1] -= 2.5 * np.log10(1 + delta)
            tests.append((j, str(lo), mock, truth["period"] * 60))
    order = np.random.default_rng(9821).permutation(len(tests))
    results = {i: search(tests[i][2]) for i in order}
    # Unmask only after scoring every series. The last row uses the
    # published short period as a check on this replay of the selection.
    labels = [
        ("J0526", 20.506243 * 60),
        ("J2320", 3314.7998),
        ("J0640", 2236.0160),
        ("J2130", 2360.4062),
        ("J0533", 1233.9729),
        ("J1946", 2013.82141),
        ("J2055", 3380.8701),
        ("J2228", 1713.58282),
    ]
    rows = []
    for i, (j, kind, a, period) in enumerate(tests):
        info, peaks = results[i]
        name, reference = labels[j]
        target = period if period else reference
        recovered = [
            p for p in peaks if p["keep"] and abs(p["f"] - 172800 / target) * info["span"] < 1
        ]
        rows.append(
            dict(
                name=name,
                test=kind,
                selected=info["selected"],
                correct=bool(recovered),
                peak=peaks[0]["wave"] if peaks else np.nan,
                n=a.shape[1],
            )
        )
    table = pd.DataFrame(rows)
    table.to_csv(J / "controls.csv", index=False)
    print(table[table.test == "observed"].to_string(index=False))
    print(table.groupby("test")[["selected", "correct"]].sum())
    assert table[table.test == "observed"].correct.all()


if __name__ == "__main__":
    run()
