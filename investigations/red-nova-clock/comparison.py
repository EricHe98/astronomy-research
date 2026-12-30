"""Timing comparison set using the same Villanova detrending for every star."""

from obtain import CACHE, download, write
from timing import EPOCH, PERIOD, delay
import numpy as np
import pandas as pd
import io
from concurrent.futures import ThreadPoolExecutor


def subjects():
    path = download(
        CACHE / "kirk.tsv",
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
        {"-source": "J/AJ/151/68/catalog", "-out.max": "4000"},
        b"KIC",
    )
    a = [
        s
        for s in path.read_text(encoding="utf8").splitlines()
        if s.strip() and not s.startswith("#")
    ]
    d = pd.read_csv(
        io.StringIO("\n".join(a[:1] + a[3:])), sep="\t", skipinitialspace=True
    )
    assert 2600 < len(d) < 4000
    z = d[
        d.Per.between(0.30, 0.65) & (d.Morph >= 0.8) & d.BJD0.notna() & d.Kpmag.notna()
    ].copy()
    z["dist"] = (
        ((z.Per - 0.4579485) / 0.08) ** 2
        + ((z.Morph - 0.95) / 0.08) ** 2
        + ((z.Kpmag - 12.26) / 1.5) ** 2
    )
    return z.sort_values(["dist", "KIC"]).drop_duplicates("KIC").iloc[:65]


def bins(t, f, period, epoch):
    rows = []
    for j in np.unique(np.floor((t + 47) / 24)):
        k = np.floor((t + 47) / 24) == j
        if k.sum() <= 250:
            continue
        tm = t[k]
        q = (tm - epoch) / period
        a = delay(EPOCH + q * PERIOD, f[k])
        rows.append([j, k.sum(), tm.mean(), *(a[:3] * period / PERIOD), a[-1]])
    return np.asarray(rows).reshape((-1, 7))


def field_star(r):
    path = download(
        CACHE / f"keb-{r.KIC}.tsv",
        "https://keplerebs.villanova.edu/data/",
        {"k": f"{r.KIC}.00", "cadence": "lc", "data": "data"},
        b"raw_flux",
        timeout=60,
    )
    t, f = np.loadtxt(path, usecols=[0, 6], unpack=True)
    ok = np.isfinite(t + f)
    frame = pd.DataFrame(
        bins(t[ok] - 55000, f[ok], r.Per, r.BJD0 - 55000),
        columns="block n t s2 s4 s6 amp".split(),
    )
    if not len(frame):
        frame.loc[0] = [np.nan, 0, np.nan, np.nan, np.nan, np.nan, np.nan]
    return frame.assign(
        kic=r.KIC, period=r.Per, epoch=r.BJD0, morph=r.Morph, kp=r.Kpmag
    )


def get():
    z = subjects()
    assert z.iloc[0].KIC == 9832227
    print(z.head(3).to_string(), flush=1)
    out = []
    with ThreadPoolExecutor(3) as ex:
        for j, g in enumerate(ex.map(field_star, z.itertuples())):
            out.append(g)
            if j % 10 == 0:
                print(j, len(g), flush=1)
    write(pd.concat(out), "comparison")


if __name__ == "__main__":
    get()
