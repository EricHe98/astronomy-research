"""DR4 field photometry, positive controls and a three-frequency counterpart search."""

import hashlib, time, requests, io
import numpy as np
import pandas as pd
from obtain import C, RA, DEC
from astropy.time import Time

ESA = "https://gea.esac.esa.int/"
FIELD = """select top 20000 g.source_id,g.ra,g.dec,g.phot_g_mean_mag,g.bp_rp,f.has_epoch_photometry
from gaiadr4.gaia_source g join gaiadr4.all_source_flags f on g.source_id=f.source_id
where 1=contains(point('ICRS',g.ra,g.dec),circle('ICRS',81.60158,-68.78489,0.052))
order by g.source_id"""


def tap(query):
    C.mkdir(exist_ok=True, parents=True)
    fn = C / (hashlib.sha256(query.encode()).hexdigest()[:20] + ".csv")
    if not fn.exists():
        response = requests.post(
            ESA + "tap-server/tap/async",
            data={
                "LANG": "ADQL",
                "REQUEST": "doQuery",
                "FORMAT": "csv",
                "QUERY": query,
                "PHASE": "RUN",
            },
            allow_redirects=False,
            timeout=60,
        )
        response.raise_for_status()
        job = response.headers["Location"].replace("http:", "https:")
        for _ in range(180):
            time.sleep(4)
            r = requests.get(job + "/phase", timeout=45)
            r.raise_for_status()
            if r.text.strip() == "COMPLETED":
                break
            if r.text.strip() in ("ERROR", "ABORTED"):
                raise ValueError(requests.get(job + "/error", timeout=45).text[:800])
        else:
            raise TimeoutError(job)
        r = requests.get(job + "/results/result", timeout=90)
        r.raise_for_status()
        assert "source_id" in r.text.splitlines()[0].lower()
        fn.write_bytes(r.content)
    return pd.read_csv(fn, dtype={"source_id": str})


def field():
    stars = tap(FIELD)
    assert len(stars) < 20000
    stars["east"] = (stars.ra - RA) * np.cos(np.radians(DEC)) * 3600
    stars["north"] = (stars.dec - DEC) * 3600
    return stars[(stars.east.abs() <= 121.8) & (stars.north.abs() <= 121.8)].copy()


# The selected DR4 source IDs share HEALPix region 801103 and all lie
# strictly within row group 1 of this file. Read just the relevant columns.
FILE = (
    "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/"
    "data/region=801103/sector_001/EpochPhotometry_801103_001_004.parquet"
)
SIZE = 202552529
RANGES = [
    (
        SIZE - 131072,
        SIZE - 1,
        "f99f0b10fc0e3557ca879ad3a9849d0f0c79a25935966a6e9201b972c59cff16",
    ),
    (
        133643993,
        150775662,
        "f954a6b4a71bec06a58bddb07e04752c27ac1738260b524250f4176a0c37bef6",
    ),
    (
        199230186,
        200209093,
        "f0c416d99639c355297f8049a723d14bfad4f6786c6e8ef39c2b6cc4478eea28",
    ),
]


def retrieve(lo, hi, sha):
    p = C / f"{sha}.part"
    if p.exists():
        b = p.read_bytes()
    else:
        with requests.get(
            FILE, headers={"Range": f"bytes={lo}-{hi}"}, stream=True, timeout=(20, 120)
        ) as r:
            r.raise_for_status()
            if (
                r.status_code != 206
                or r.headers.get("Content-Range") != f"bytes {lo}-{hi}/{SIZE}"
            ):
                raise RuntimeError("Expected byte ranges of the indexed DR4 table")
            b = r.content
    if len(b) != hi - lo + 1 or hashlib.sha256(b).hexdigest() != sha:
        raise ValueError(f"DR4 partition mismatch in range {lo}-{hi}")
    if not p.exists():
        p.write_bytes(b)
    return b


def sample():
    import pyarrow.parquet as pq
    import pyarrow.compute as pc
    import pyarrow as pa

    src = field()
    ids = src.source_id.astype("int64")
    assert src.has_epoch_photometry.all() and ids.is_unique
    # Preserve the file offsets for PyArrow without requesting unrelated columns.
    buf = io.BytesIO()
    buf.write(b"PAR1")
    for lo, hi, sha in RANGES:
        buf.seek(lo)
        buf.write(retrieve(lo, hi, sha))
    f = pq.ParquetFile(buf)
    row = f.metadata.row_group(1)
    assert row.column(1).path_in_schema == "source_id"
    assert (
        row.column(1).statistics.min
        < ids.min()
        <= ids.max()
        < row.column(1).statistics.max
    )
    table = f.read_row_group(
        1,
        columns=[
            "source_id",
            "transit_id",
            "g_n_obs",
            "g_obs_time",
            "g_flux",
            "transit_proc_flags",
        ],
    )
    d = table.filter(pc.is_in(table["source_id"], value_set=pa.array(ids))).to_pandas()
    d["source_id"] = d.source_id.astype(str)
    assert set(d.source_id) == set(src.source_id) and len(d) == 145429
    assert not d.duplicated(["source_id", "transit_id"]).any()
    return src, d


BENCH = ["4658489067332871552", "4658489071683565312", "4658488315749416320"]


def pack_stars(stars, d):
    sel = d.dropna(subset=["g_obs_time", "g_flux"])
    sel = sel[(sel.g_n_obs > 0) & (sel.g_flux > 0)].sort_values(
        ["source_id", "g_obs_time"]
    )
    assert stars.source_id.is_monotonic_increasing
    n = (
        sel.groupby("source_id")
        .size()
        .reindex(stars.source_id, fill_value=0)
        .to_numpy()
    )
    assert n.sum() == len(sel)
    t = (
        Time(2455197.5 + sel.g_obs_time.to_numpy(), format="jd", scale="tcb").tdb.jd
        - 2457000
    )
    return dict(
        sid=stars.source_id.to_numpy("int64"),
        east=stars.east.to_numpy(),
        north=stars.north.to_numpy(),
        mag=stars.phot_g_mean_mag.to_numpy(),
        count=n,
        time=t,
        flux=sel.g_flux.to_numpy("f4"),
        quality=(
            (sel.g_n_obs >= 7) & ((sel.transit_proc_flags & 0xF800) == 0)
        ).to_numpy(),
    )


def strict(a):
    # Retrospective stress. Discard thin transits and cosmetic/attitude warnings.
    k = a["quality"]
    i = np.repeat(np.arange(len(a["sid"])), a["count"])
    return dict(
        a,
        count=np.bincount(i[k], minlength=len(a["sid"])),
        time=a["time"][k],
        flux=a["flux"][k],
        quality=k[k],
    )


def star(a, i):
    cuts = np.r_[0, a["count"].cumsum()]
    k = slice(*cuts[i : i + 2])
    return a["time"][k], a["flux"][k].astype(float)


def power(t, y, fr):
    # Floating mean, equal transit weights. Rank one result against the maxima
    # over the same field and the same three frequencies in every control.
    q = np.asarray(fr).ravel()
    arg = 2 * np.pi * (t[:, None] - t.mean()) * q
    c = np.cos(arg)
    u = np.sin(arg)
    c -= c.mean(0)
    u -= u.mean(0)
    a = (c * c).sum(0)
    b = (u * u).sum(0)
    d = (c * u).sum(0)
    Y = y - y.mean()
    v = Y @ c
    w = Y @ u
    bs = (w * a - v * d) / (a * b - d * d)
    bc = (v * b - w * d) / (a * b - d * d)
    return ((v * bc + w * bs) / (Y @ Y)).reshape(np.shape(fr)), (
        np.hypot(bs, bc) / np.median(y) * 1e3
    ).reshape(np.shape(fr))


def sweep(a):
    from spatial import NEAR, F

    freq = np.r_[F, NEAR]
    trials = np.c_[freq / 2, freq, 2 * freq]
    trials[0, 2] = 14.01223
    I = np.flatnonzero(a["count"] >= 24)
    rank = np.empty((len(I), len(freq), 3))
    for j, i in enumerate(I):
        t, y = star(a, i)
        R, _ = power(t, y, trials)
        # Exact monotone normalization for white Gaussian noise with unequal
        # sample sizes. The empirical trials, not this proxy, calibrate the maximum.
        rank[j] = -np.log1p(-R) * (0.5 * (len(y) - 3))
    assert np.all(np.isfinite(rank))
    best = rank.max(axis=(0, 2))
    order = np.argsort(-rank[:, 0, :].max(axis=1))
    return I[order], best, rank[order, 0, :]


def standard(a):
    from spatial import phase

    fr = np.array([0.76174, 0.762049, 1.099566, 1.26622, 3.50306, 7.00612, 14.01223])
    for j, k in enumerate(BENCH):
        (i,) = np.flatnonzero(a["sid"] == int(k))
        t, y = star(a, i)
        if j == 0:
            m = (phase(t) < -0.05) | (phase(t) > 0.2)
            t, y = t[m], y[m]
        r, amp = power(t, y, fr)
        assert r[[0, 2, 3][j]] > [0.25, 0.14, 0.54][j]
        if j == 0:
            np.testing.assert_allclose(amp[:2], [9.416, 2.077], atol=0.002)
        print("Gaia", k, len(t), "explained fractions", r.round(4), "ppt", amp.round(3))
