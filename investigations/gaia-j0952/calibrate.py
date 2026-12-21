"""Real standards, simulated detached binaries and day-group nulls."""

import sys
import warnings

import numpy as np
import pandas as pd
from astropy.constants import G, M_sun, R_sun, c

from archive import DAY, MANIFEST, TAG, P, batch, series, target
from screen import candidates, events, scan, summarize
from search import fit

GM = G.value * M_sun.value
RAD = R_sun.value


def system(rng, low, high):
    # Conditional on a geometrical eclipse. Reject Roche lobe overflow.
    for _ in range(1000):
        p = 60 * np.exp(rng.uniform(np.log(low), np.log(high)))
        m = rng.uniform(0.18, 0.75, 2)
        a = (GM * m.sum() * (p / (2 * np.pi)) ** 2) ** (1 / 3) / RAD
        q = m / m[::-1]
        lobe = 0.49 * q ** (2 / 3) / (0.6 * q ** (2 / 3) + np.log1p(q ** (1 / 3)))
        radius = 0.0112 * np.sqrt((1.44 / m) ** (2 / 3) - (m / 1.44) ** (2 / 3))
        radius *= rng.uniform(1.0, np.where(m < 0.35, 1.9, 1.2))
        r = radius / a
        if np.all(r < 0.94 * lobe):
            break
    else:
        raise ValueError("No detached draw")
    impact = rng.uniform(0.0, 1.0)
    cs = impact * r.sum()
    temp = np.exp(rng.uniform(np.log(7000.0), np.log(38000.0), 2))
    chirp = m.prod() ** 0.6 / m.sum() ** 0.2
    pdot = -96 / 5 * (2 * np.pi) ** (8 / 3) * (GM * chirp / c.value**3 / p) ** (5 / 3)
    phase = rng.uniform()
    return dict(p=p, m=m, a=a, r=r, cs=cs, temp=temp, chirp=chirp, pdot=pdot, phase=phase)


def overlap(d, r, s):
    # Projected circular area of intersection of two stellar discs.
    core = np.pi * min(r, s) ** 2
    a = np.where(d <= abs(r - s), core, 0.0)
    part = (d > abs(r - s)) & (d < r + s)
    v = d[part]
    z = (v**2 + r**2 - s**2) / (2 * v)
    a[part] = (
        r * r * np.arccos(np.clip(z / r, -1, 1))
        + s * s * np.arccos(np.clip((v - z) / s, -1, 1))
        - v * np.sqrt(np.maximum(0, r * r - z * z))
    )
    return a


def modulation(model, t, dt, wl):
    # Uniform-brightness disks, approximate ellipsoidal response and beaming.
    # No signal-generation code is shared with the period detector.
    p, m, r, T, cs, a = [model[k] for k in ("p", "m", "r", "temp", "cs", "a")]
    seconds = t[..., None] * 86400 + np.asarray(dt)[..., None] * ((np.arange(15) + 0.5) / 15 - 0.5)
    phase = model["phase"] + seconds / p - 0.5 * model["pdot"] * (seconds / p) ** 2
    angle = phase * (2 * np.pi)
    d = np.hypot(np.sin(angle), np.cos(angle) * cs)
    disk = overlap(d, r[0], r[1])
    x = 1.438777e7 / np.asarray(wl)[..., None] / T
    intensity = 1 / np.expm1(x)
    light = intensity * np.pi * r**2
    total = light.sum(-1)
    block = np.where(np.cos(angle) > 0, intensity[..., 0, None], intensity[..., 1, None]) * disk
    ellip = (light * 1.4 * (m[::-1] / m) * r**3 * (1 - cs**2)).sum(-1)
    vel = np.array([1.0, -1.0]) * 2 * np.pi * (a * RAD / p) * m[::-1] / m.sum() * np.sqrt(1 - cs**2)
    beam = (light * vel / c.value * x / (1 - np.exp(-x))).sum(-1)
    y = (beam[..., None] * np.sin(angle) - ellip[..., None] * np.cos(2 * angle) - block) / total[
        ..., None
    ]
    return np.mean(y, axis=-1)


def inject_g(t, model):
    s = t.copy()
    baseline = np.nanmedian(s[1], axis=0)
    delta = modulation(model, t[0], 4.4, 625.0)
    s[1] += baseline[None, :] * delta
    return s


def shift(a, key, test):
    rng = np.random.default_rng([int(key, 16), 20261221, test])
    b = a.copy()
    t = np.nanmedian(b[0], axis=1)
    ix = np.argsort(t)
    groups = np.cumsum(np.r_[True, np.diff(t[ix]) > 1.0])
    b[0, ix] += rng.uniform(-0.5, 0.5, size=int(groups.max()) + 1)[groups, None]
    return b


def best(name, a, idx):
    dest = P / (name + ".csv")
    if not dest.exists():
        z = fit(a, idx)
        if not len(z):
            return None
        z.head(1).to_csv(dest, index=False, float_format="%.12g")
    return pd.read_csv(dest).iloc[0]


def standards():
    rows = []
    for r in MANIFEST[MANIFEST.role == "reference"].itertuples():
        order = target(r.source_id)
        a = series(order)
        idx = events(r.source_id)[1] if scan(a)["repeat"] else []
        z = best("check_" + r.tag, a, idx) if len(idx) >= 8 else None
        rows.append(dict(sid=r.source_id, n=len(idx), period=z.period if z is not None else np.nan))
    v = pd.DataFrame(rows)
    print(v.to_string(index=False), flush=True)
    assert len(v) == 8
    winner = v.loc[v.sid.eq("2931430078489330944"), "period"].item()
    assert abs(1.0 / winner - 2.0 / 1422.548655) * 2000 * DAY < 1


def inject(limit=None):
    results = []
    slots = 0
    for name, stars in MANIFEST[MANIFEST.role.eq("inject")].groupby("batch"):
        q = batch(name)
        for r in stars.itertuples():
            a = series(q[q.source_id == r.source_id])
            for low, high in [(5, 10), (10, 20), (20, 40), (40, 60)]:
                rng = np.random.default_rng([int(r.tag, 16), low, 20261220])
                model = system(rng, low, high)
                data = inject_g(a, model)
                ok = scan(data)["repeat"]
                idx = candidates(data).index.to_numpy() if ok else []
                days = summarize(data).get("events", 0) if ok else 0
                row = dict(
                    tag=r.tag,
                    low=low,
                    days=days,
                    n=len(idx),
                    repeated=ok,
                    eligible=len(idx) >= 8,
                    correct=False,
                )
                if row["eligible"]:
                    z = best("draw_" + r.tag + "_" + str(low), data, idx)
                    slots += 1
                    if z is not None:
                        freq = (1.0 - model["pdot"] * z.mid / model["p"]) / model["p"]
                        delta = min(abs(1.0 / z.period - j * freq) for j in [1, 2]) * z.b
                        row.update(
                            p=z.period,
                            truth=1.0 / freq,
                            drift=delta,
                            correct=bool(delta < 1),
                            gain=z.gain,
                        )
                results.append(row)
                if slots == limit:
                    print(row)
                    return
        print("trials", len(results), slots, flush=True)
    v = pd.DataFrame(results)
    assert len(v) == 672
    v.to_csv(P / "injections.csv", index=False)
    print(v.groupby("low")[["repeated", "eligible", "correct"]].sum(), flush=True)
    print("Eight distinct days", v[v.days >= 8].groupby("low").correct.agg(["size", "sum"]))


def control(count):
    a, idx = events()
    real = pd.read_csv(P / "cycles.csv").iloc[0]
    out = []
    for j in range(count):
        r = best("southernWD_null_" + TAG + "_" + str(j), shift(a, TAG, j), idx)
        out.append(
            dict(run=j, gain=r.gain if r is not None else 0.0, n=r.matches if r is not None else 0)
        )
        if j % 10 == 0:
            print("control", j, flush=True)
    v = pd.DataFrame(out)
    v.to_csv(P / "nulls.csv", index=False)
    print("nulls", len(v), v.gain.max(), sum(v.gain >= real.gain), flush=True)


if __name__ == "__main__":
    full = "all" in sys.argv
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        standards()
        inject(None if full else 1)
        control(128 if full else 1)
