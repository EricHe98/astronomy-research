import time
from pathlib import Path

import pandas as pd
import requests
from astropy.table import Table

HERE = Path(__file__).resolve().parent
C = HERE.parents[1] / "data/cache"
D = pd.read_csv(HERE / "dispositions.csv", dtype={"targetid": str}).set_index("rank")
KEY = [3, 283, 1, 18, 9, 11, 2, 8, 13, 276, 378, 575, 671, 739, 869, 916, 968]


def cone(i):
    C.mkdir(parents=True, exist_ok=True)
    dest = C / f"gator{i}"
    if not dest.exists():
        n = D.loc[i]
        u = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
        par = dict(
            catalog="ztf_objects_dr24",
            spatial="cone",
            objstr=f"{n.target_ra:.9f} {n.target_dec:+.9f}",
            radius="5.04",
            radunits="arcsec",
            outfmt="1",
        )
        r = requests.get(u, params=par, timeout=45)
        r.raise_for_status()
        if b"RowsRetrieved" not in r.content:
            raise ValueError(r.text[:120])
        dest.write_bytes(r.content)
        time.sleep(0.8)
    s = Table.read(dest, format="ascii.ipac").to_pandas()
    return s[s.dist <= 2].sort_values(
        ["filtercode", "ngoodobsrel", "oid"], ascending=[True, False, True]
    )


def obtain():
    for i in list(dict.fromkeys(KEY + D.index.tolist())):
        try:
            a = cone(i)
            print(i, len(a), a.ngoodobsrel.sum(), flush=True)
        except Exception as e:
            print(i, repr(e)[:160], flush=True)
            if "429" in str(e):
                break


def fields():
    """Use the archive's public DR24 partition files if the cone service is busy."""
    import io

    import numpy as np
    import pyarrow.parquet as pq

    folder = C / "phot"
    folder.mkdir(parents=True, exist_ok=True)
    session = requests.Session()
    for i in list(dict.fromkeys(KEY + D.index.tolist())):
        if not (C / f"gator{i}").exists():
            print("missing cone", i, flush=True)
            continue
        a = cone(i)
        bands = (
            ["zg", "zr", "zi"]
            if i in [3, 1, 2, 18]
            else ["zg", "zr"]
            if i in KEY
            else ["zg"]
        )
        for r in a[a.filtercode.isin(bands) & (a.ngoodobsrel >= 3)].itertuples():
            dest = folder / f"{i}_{r.oid}.npz"
            if dest.exists():
                continue
            field = int(r.field)
            url = (
                "https://irsa.ipac.caltech.edu/data/ZTF/lc/lc_dr24/"
                f"{field // 1000}/field{field:06d}/ztf_{field:06d}_{r.filtercode}_"
                f"c{int(r.ccdid):02d}_q{int(r.qid)}_dr24.parquet"
            )
            try:
                time.sleep(1.2)
                response = session.get(url, timeout=120)
                response.raise_for_status()
                content = response.content
                columns = [
                    "objectid",
                    "objra",
                    "objdec",
                    "hmjd",
                    "mag",
                    "magerr",
                    "catflags",
                ]
                source = io.BytesIO(content)
                cat = pq.ParquetFile(source)
                ids = cat.read(columns=["objectid"]).column(0).to_numpy()
                (idx,) = np.flatnonzero(ids == int(r.oid))
                row = cat.read(columns=columns).slice(int(idx), 1).to_pylist()[0]
                assert row["objectid"] == int(r.oid)
                assert (
                    np.hypot(
                        (row["objra"] - r.ra) * np.cos(np.radians(r.dec)),
                        row["objdec"] - r.dec,
                    )
                    * 3600
                    < 0.25
                )
                assert len(row["hmjd"]) == int(r.nobsrel)
                np.savez_compressed(dest, **row)
                print(i, r.oid, int(r.nobsrel), len(content), flush=True)
            except Exception as e:
                print("fail", i, r.oid, str(e)[:160], flush=True)
                if "429" in str(e):
                    return


from io import StringIO

import numpy as np


def export(ids=None):
    """Preserve nightly medians per object, not the millions of unrelated rows."""
    info = []
    t = []
    night = []
    oid = []
    for i in D.index if ids is None else ids:
        a = cone(i)
        for r in a.itertuples():
            if (
                r.ngoodobsrel < 3
                or (i not in KEY and r.filtercode != "zg")
                or (r.filtercode == "zi" and i not in (1, 2, 3, 18))
            ):
                continue
            dest = C / "phot" / f"{i}_{r.oid}.npz"
            if not dest.is_file():
                print("missing", i, r.oid)
                info.append([i, r.filtercode, str(r.oid), r.dist, r.nobsrel, -1, 0])
                continue
            with np.load(dest) as f:
                x = f["hmjd"]
                y = f["mag"]
                e = f["magerr"]
                good = (
                    np.isfinite(x + y + e) & (e > 0) & (e < 0.5) & (f["catflags"] == 0)
                )
                assert int(f["objectid"]) == int(r.oid) and len(x) == r.nobsrel
            g = (
                pd.DataFrame({"hmjd": x[good], "mag": y[good]})
                .groupby(np.floor(x[good]))
                .median()
            )
            info.append(
                [i, r.filtercode, str(r.oid), r.dist, r.nobsrel, good.sum(), len(g)]
            )
            t.extend(g.hmjd.to_numpy())
            night.extend(g.mag.to_numpy())
            oid.extend([len(info) - 1] * len(g))
    return {
        "objects": pd.DataFrame(
            info, columns="rank band oid dist raw good nights".split()
        ).to_csv(index=False, lineterminator="\n"),
        "hmjd": np.array(t),
        "mag": np.asarray(night),
        "object": np.asarray(oid, dtype="i2"),
    }


def strongest(t, y, t0, k=3, earlier=False):
    far = np.abs(t - t0) >= 400
    base = (t < t0 - 400) if earlier else far
    if base.sum() < 10:
        return np.nan, np.nan, 0
    baseline = np.median(y[base])
    # Test one complete window starting at each observed night. Fifty-nine
    # empty nights contribute no measurements. Never bridge the event gap.
    x = t[far]
    v = y[far]
    best = (-np.inf, np.nan, 0)
    end = np.searchsorted(x, x + 60, side="right")
    for j, b in enumerate(end):
        if b - j < k:
            continue
        contrast = baseline - np.median(v[j:b])
        if contrast > best[0]:
            best = (contrast, x[j], b - j)
    return best if best[2] else (np.nan, np.nan, 0)


def check(packet):
    a = pd.read_csv(StringIO(str(packet["objects"])), dtype={"oid": str})
    t, y, idx = (packet[n] for n in ("hmjd", "mag", "object"))
    out = []
    for j, r in a.iterrows():
        cut = idx == j
        assert sum(cut) == r.nights and np.all(np.diff(t[cut]) > 0)
        tt = t[cut]
        yy = y[cut]
        t0 = D.loc[r["rank"]].min_mjd
        c, day, n = strongest(tt, yy, t0)
        pre = strongest(tt, yy, t0, earlier=True)[0]
        five = strongest(tt, yy, t0, k=5)[0]
        away = abs(tt - t0) >= 400
        out.append([c, day, n, pre, five, away.sum()])
    a[["delta", "start", "n", "pre", "five", "distant"]] = out
    # Compare fields individually. Within each band use the most nights,
    # then closest entry. Also expose disagreement with other entries.
    pick = a.sort_values(
        ["nights", "dist", "oid"], ascending=[False, True, True]
    ).drop_duplicates(["rank", "band"])
    return a, pick.sort_values(["rank", "band"])


if __name__ == "__main__":
    obtain()
    fields()
    packet = export()
    print(check(packet)[1].to_string(index=False))
