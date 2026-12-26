"""Controls outside the primary sample. No science-target light curves here."""

import json
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import requests
from light import fetch
from orbits import P, tap
from pulse import Curve, decide, scan
from scipy.spatial import cKDTree


def xyz(ra, dec):
    r, d = np.deg2rad(ra), np.deg2rad(dec)
    return np.column_stack([np.cos(r) * np.cos(d), np.sin(r) * np.cos(d), np.sin(d)])


FIELDS = [1, 28, 61]


def comparisons():
    tabs = []
    for sec in FIELDS:
        f = P / f"spoc{sec}.csv"
        if not f.exists():
            r = requests.get(
                f"https://archive.stsci.edu/hlsps/tess-spoc/target_lists/s{sec:04d}.csv", timeout=90
            )
            r.raise_for_status()
            f.write_bytes(r.content)
        tabs.append(pd.read_csv(f).set_index("#TIC_ID"))
    allids = sorted(set.intersection(*(set(t.index) for t in tabs)))
    a = tabs[0].loc[allids]
    d = pd.concat([tap("controls"), tap("primary")])
    sep = cKDTree(xyz(d.ra, d.dec)).query(xyz(a.RA, a.DEC))[0] * 206265
    return np.random.default_rng(20261225).choice(a.index[sep > 180], 64, replace=False).tolist()


def retrieve(tics):
    def one(pair):
        try:
            fetch(*pair)
        except Exception as e:
            print(pair, str(e)[:110], flush=True)

    with ThreadPoolExecutor(8) as pool:
        list(pool.map(one, [(tic, s) for tic in tics for s in FIELDS]))


HEIGHT = [0.2, 0.4, 0.7, 1.0, 1.5]


def inject(curve, centers, height, duration, b, u):
    # Small lens on a limb-darkened source, intentionally different from the search box.
    t = curve.t
    dt = curve.dt
    model = np.zeros_like(t)
    for tc in centers:
        ix = np.where(abs(t - tc) < duration / 2 + dt)[0]
        sub = t[ix, None] + np.arange(-5, 6) * dt / 11
        mu2 = 1 - b * b - (2 * (sub - tc) / duration) ** 2
        intensity = np.where(mu2 > 0, (1 - u + u * np.sqrt(np.maximum(mu2, 0))) / (1 - u / 3), 0.0)
        model[ix] += height * intensity.mean(1)
    return Curve(t, (1 + curve.y / 1000) * (1 + model / 1000), dt, curve.meta)


def experiment(o, data, offset):
    d = scan(o, data, "D", shift=offset)
    if d is None:
        return False, False, None
    v = scan(o, data, "V", d, shift=offset)
    return bool(d["snr"] >= 4), decide(d, v)["passed"], d


def run():
    records = []
    roster = json.loads((P / "plan.json").read_text())
    pool = [
        r
        for r in roster.values()
        if 65 < r["period"] < 100 and r["id"] not in [5213080743808714112, 4763604543604790272]
    ]
    for tic in comparisons():
        file = P / f"trial{tic}.json"
        if not file.exists():
            rng = np.random.default_rng(tic)
            data = {s: Curve(*fetch(tic, s)) for s in FIELDS}
            row = dict(tic=tic, inputs=[d.meta for d in data.values()], null=[], injected=[])
            for j in range(16):
                source = pool[rng.integers(len(pool))]
                n = round((1339 - source["tc"]) / source["period"])
                R = np.array([[1, n], [0, 1]])
                cov = R @ source["cov"] @ R.T
                o = dict(
                    tc=1339.0,
                    period=81.8,
                    duration=source["duration"],
                    cov=cov,
                    events=[[1, 0, "D"], [28, 9, "V"], [61, 20, "D"]],
                )
                shift = rng.uniform(-10.0, 10.0)
                a, z, _ = experiment(o, data, shift)
                row["null"].append([a, z])
                if j % 4:
                    continue
                b = rng.random()
                dur = np.clip(o["duration"] * np.exp(0.15 * rng.normal()), 0.05, 1.25)
                u = rng.uniform(0.4, 0.8)
                delta = rng.multivariate_normal([0.0, 0.0], cov)
                for height in HEIGHT:
                    mock = {
                        s: inject(
                            data[s],
                            [o["tc"] + shift + k * o["period"] + delta[0] + k * delta[1]],
                            height,
                            dur,
                            b,
                            u,
                        )
                        for s, k, _ in o["events"]
                    }
                    a, z, d = experiment(o, mock, shift)
                    hit = z and all(
                        abs(d["dt"] - delta[0] + k * (d["dp"] - delta[1])) < dur / 2
                        for _, k, _ in o["events"]
                    )
                    row["injected"].append([height, a, z, bool(hit)])
            file.write_text(json.dumps(row))
        records.append(json.loads(file.read_text()))
    null = np.array([r["null"] for r in records])
    trials = np.concatenate([r["injected"] for r in records])
    print("null", null.shape, null.sum((0, 1)), flush=True)
    for h in HEIGHT:
        t = trials[trials[:, 0] == h]
        print(h, len(t), t[:, 1:].sum(0), flush=True)
    (P / "trials.json").write_text(json.dumps(records, indent=2))


if __name__ == "__main__":
    retrieve(comparisons())
    run()
