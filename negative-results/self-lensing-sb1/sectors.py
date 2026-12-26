"""Geometry-only assignment. No access to light curves."""

import json

import numpy as np
import pandas as pd
import requests
from astropy.time import Time
from orbits import (
    HERE,
    TIC,
    P,
    benchmarks,
    digest,
    parent,
    select,
    tap,
)


def footprint(d, filename):
    from tess_stars2px import tess_stars2px_function_entry as stars

    path = P / filename
    if not path.exists():
        frames = []
        sc = None
        for j in range(0, len(d), 250):
            z = d.iloc[j : j + 250]
            a, _, _, s, cam, ccd, x, y, sc = stars(
                z.source_id.values, z.ra.values, z.dec.values, scInfo=sc
            )
            frames.append(pd.DataFrame(dict(source_id=a, sector=s, camera=cam, ccd=ccd, x=x, y=y)))
        allsky = pd.concat(frames)
        allsky[allsky.sector.between(1, 111)].to_csv(path, index=False)
    return pd.read_csv(path)


def special(d, filename="special.csv"):
    from tess_stars2px import tess_stars2px_function_entry as stars

    f = P / filename
    if not f.exists():
        a, _, _, s, cam, ccd, x, y, _ = stars(
            d.source_id.values, d.ra.values, d.dec.values, trySector=1751
        )
        pd.DataFrame(dict(source_id=a, sector=s, camera=cam, ccd=ccd, x=x, y=y)).to_csv(
            f, index=False
        )
    return pd.read_csv(f)


def cadences(sector):
    # The public bulk script is a list of timestamps. Never execute it.
    import re

    path = P / f"ffi{sector}.sh"
    if not path.exists():
        u = f"https://archive.stsci.edu/missions/tess/download_scripts/sector/tesscurl_sector_{sector}_ffic.sh"
        r = requests.get(u, timeout=240)
        r.raise_for_status()
        path.write_bytes(r.content)
    stamps = np.unique(re.findall(rb"tess(\d{13})-s\d{4}-", path.read_bytes()))
    t = pd.to_datetime(stamps.astype(str), format="%Y%j%H%M%S")
    dt = (1800 if sector <= 26 else 200) / 86400.0
    times = Time(t.to_numpy(), format="datetime64", scale="utc").tdb.jd - 2457000
    assert len(times) > 100
    chunks = np.split(times, 1 + np.flatnonzero(np.diff(times) > 1.6 * dt))
    return [(chunk[0], chunk[-1] + dt) for chunk in chunks]


def boundaries():
    for name, tag in [("ffi_times", "FFI_observation")]:
        path = P / (name + ".csv")
        if not path.exists():
            r = requests.get(f"https://tess.mit.edu/public/files/TESS_{tag}_times.csv", timeout=90)
            r.raise_for_status()
            path.write_bytes(r.content)
    a = pd.read_csv(P / "ffi_times.csv", comment="#")
    a = a[a.Sector.between(1, 111)].copy()
    # Replace invalid or <17 d coverage estimates from actual FFI inventories.
    replace = [26, 78, 92, 93, 94, 95, 96, 1751]
    a = a[~a.Sector.isin(replace)].copy()
    windows = {s: cadences(s) for s in replace}
    for name in ("Start Time", "End Time"):
        a[name] = Time(a[name].tolist(), format="iso", scale="utc").tdb.jd - 2457000
    for i, r in a.iterrows():
        windows.setdefault(int(r.Sector), []).append((r["Start Time"], r["End Time"]))
    return windows


def split(o, sectors, windows):
    # Use nominal event centers. Window boundaries are a forecast, not good-cadence flags.
    p, t = o["period"], o["tc"]
    obs = []
    for s in sorted(set(sectors)):
        for a, b in windows[s]:
            for k in range(int(np.ceil((a - t) / p)), int(np.floor((b - t) / p)) + 1):
                obs.append((int(s), k))
    obs = sorted(set(obs), key=lambda v: v[1])
    unique = list(dict.fromkeys(s for s, k in obs))
    return [
        [s, k, "DV"[(unique.index(s) if len(unique) > 1 else j) % 2]]
        for j, (s, k) in enumerate(obs)
    ]


def freeze(secondary=False):
    if secondary:
        # Secondary data are accessed only after all primary decisions and calibration.
        from verify import verify

        verify()
        d = parent("secondary")
        assert not set(d.source_id) & set(parent().source_id)
        fp = pd.concat([footprint(d, "fp_secondary.csv"), special(d, "special_secondary.csv")])
    else:
        d = parent()
        c = tap("controls").drop_duplicates("source_id")
        fp = pd.concat(
            [footprint(c, "fpcontrols.csv"), footprint(d, "fp.csv"), special(pd.concat([c, d]))]
        )
    assert fp.source_id.isin(set(d.source_id) | set(TIC)).all()
    sectors = fp.groupby("source_id").sector.apply(list).to_dict()
    windows = boundaries()
    roster = {} if secondary else benchmarks()
    log = []

    def save(sid, o, group):
        events = split(o, sectors.get(sid, []), windows) if o else []
        if o:
            o["events"] = events
        status = (
            "covariance"
            if not o
            else ("uncovered" if not events else "single" if len(events) < 2 else "split")
        )
        log.append(
            [
                sid,
                group,
                status,
                len(set(sectors.get(sid, []))),
                " ".join(f"{which}{s}.{k}" for s, k, which in events),
            ]
        )

    for sid in list(roster):
        save(sid, roster[sid], "benchmark")
    for row in d.itertuples():
        try:
            o = select(row)
        except ValueError as err:
            if str(err) != "invalid timing covariance":
                raise
            o = None
        group = (
            ("fast" if row.phot_g_mean_mag < 13 else "faint")
            if secondary
            else ("dwarf" if row.dwarf else "other")
        )
        save(row.source_id, o, group)
        if o and len(o["events"]) >= 2:
            roster[row.source_id] = o
    table = pd.DataFrame(log, columns=["source_id", "group", "status", "sectors", "assigned"])
    target = P / "secondary_split.csv" if secondary else HERE / "split.csv"
    data = table.to_csv(index=False, lineterminator="\n").encode()
    if target.exists():
        assert target.read_text().encode() == data, "Changed sample or coverage. Do not reassign."
    else:
        target.write_bytes(data)
    print(pd.crosstab(table.group, table.status))
    print("manifest", digest(target))
    if not secondary:
        for sid in TIC:
            print(sid, roster[sid]["events"])
    path = P / ("plan_secondary.json" if secondary else "plan.json")
    path.write_text(json.dumps(roster, default=lambda v: v.item(), allow_nan=False))
    print("orbit cache", digest(path))


if __name__ == "__main__":
    import sys

    freeze("--secondary" in sys.argv)
