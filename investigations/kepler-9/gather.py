from obtain import CACHE, kepler, get, LC
import numpy as np, requests, re
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits


def initial_conditions():
    from pypdf import PdfReader

    pdf = PdfReader(get("https://arxiv.org/pdf/2604.09268v2", "jin.pdf", "pdf"))
    q = "\n".join(p.extract_text() for p in pdf.pages[-3:])
    rows = []
    for m in re.finditer(
        r"(?m)^(\d+) ((?:[+\-]?\d\.\d+e[+\-]\d+\s+){13})(\d+\.\d+)", q
    ):
        assert int(m[1]) == len(rows) + 1
        rows.append([int(m[1]), *map(float, m[2].split()), float(m[3])])
    assert len(rows) == 40, len(rows)
    np.savetxt(
        "modes.csv",
        rows,
        header="mode,mb,pb,eb,ib,wb,Mb,mc,pc,ec,ic,node_diff,wc,Mc,chi_red",
        comments="",
        delimiter=",",
        fmt="%.13g",
    )


def ground():
    url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
    p = CACHE / "koinet.tsv"
    if not p.exists():
        r = requests.get(
            url,
            params={"-source": "J/A+A/618/A41", "-out.max": "unlimited"},
            timeout=120,
        )
        r.raise_for_status()
        assert r.text.count("#Table") == 14
        p.write_bytes(r.content)
    data = {}
    for chunk in p.read_text(encoding="utf8").split("#Table")[2:]:
        name = chunk.split(":")[0].strip().split("_A41_")[1]
        data[name] = np.array(
            [
                [float(u) if u.strip() else np.nan for u in l.split("\t")]
                for l in chunk.splitlines()
                if l.startswith("245")
            ]
        )
        a = data[name]
        print(
            name,
            a.shape,
            a[0, 0] - 2450000,
            round(np.ptp(a[:, 0]) * 24, 1),
            np.nanmedian(a[:, 1:3], axis=0),
        )
    assert len(data) == 13
    np.savez_compressed(CACHE / "ground.npz", **data)


def short(rows):
    r = requests.get(LC, timeout=45)
    r.raise_for_status()
    names = sorted(set(re.findall(r"kplr003323887-\d+_slc.fits", r.text)))
    assert len(names) == 32

    def take(name):
        with fits.open(
            get(
                "https://stpubdata.s3.amazonaws.com/kepler/public/lightcurves/0033/003323887/"
                + name,
                name,
            )
        ) as h:
            assert (
                h[0].header["KEPLERID"] == 3323887 and h[1].header["BJDREFI"] == 2454833
            )
            t = h[1].data["TIME"] + 4833
            y = h[1].data["PDCSAP_FLUX"]
            keep = np.isfinite(t + y) & (h[1].data["SAP_QUALITY"] == 0)
            return t[keep], y[keep]

    with ThreadPoolExecutor(3) as pool:
        curves = list(pool.map(take, names))
    out = []
    for i, (j, e, q, t0, ok, _) in enumerate(rows):
        if not ok:
            continue
        for t, y in curves:
            x = 24 * (t - t0)
            pick = abs(x) < 9
            for other in rows[(rows[:, 0] != j) & (abs(rows[:, 3] - t0) < 0.6), 3]:
                pick &= abs(t - other) * 24 > 3
            if not all(
                (pick & (x * s > 3.5)).sum() >= 60
                and (pick & (abs(x - 2.2 * s) < 1)).sum() >= 60
                for s in [-1, 1]
            ):
                continue
            xx = x[pick]
            yy = (y[pick].astype(float) / np.median(y[pick]) - 1) * 1000
            out.extend(zip(np.full(len(xx), i), xx, yy))
    return np.array(out)


def bins(sc):
    out = []
    breaks = (np.diff(sc[:, 0]) != 0) | (
        abs(np.diff(sc[:, 1]) - 29.4244 / 1800) > 0.00005
    )
    for a in np.split(sc, 1 + np.nonzero(breaks)[0]):
        n = len(a) // 5
        if n:
            out.extend(a[: 5 * n].reshape(n, 5, 3).mean(axis=1))
    return np.array(out)


def wang():
    """Reconstruct only the upper panel's plotted markers. No absolute times."""
    from pypdf import PdfReader

    page = PdfReader(
        get("https://arxiv.org/pdf/1712.06297v1", "wang-v1.pdf", "pdf")
    ).pages[3]
    raw = page["/Resources"]["/XObject"]["/Im2"].get_data().decode("latin1")
    sections = raw.split("64.8 100.8 345.6 158.4 re W n ")[1:3]
    out = []
    for j, part in enumerate(sections):
        text = part.split("Q")[0]
        xy = np.array(
            re.findall(r"1 0 0 1 ([-.\d]+) ([-.\d]+) cm /P\d Do", text), float
        ).cumsum(axis=0)
        assert len(xy) == text.count("Do") == [247, 538][j]
        hours = (xy[:, 0] - 264.1846153846) / (345.6 / 10.4)
        mag = (180 - xy[:, 1]) / 2640
        out.extend(sorted(zip(np.full(len(xy), j), hours, 10 ** (-0.4 * mag))))
    return np.array(out)


def reduce():
    from reference import benchmark, cut, backgrounds
    from tess import collect

    arr = np.load(CACHE / "kepler.npy")
    rows = benchmark(arr)
    np.savez_compressed(
        "kepler.npz",
        events=rows,
        points=cut(arr, rows),
        short=bins(short(rows)),
        noise=backgrounds(arr, rows),
    )
    data = dict(np.load(CACHE / "ground.npz"))
    np.savez_compressed(
        "external.npz",
        tess=collect(),
        wang=wang(),
        **{k: a[:, np.any(np.isfinite(a), axis=0)] for k, a in data.items()}
    )


if __name__ == "__main__":
    from obtain import paper, kepler
    from tess import fetch

    paper()
    initial_conditions()
    kepler()
    ground()
    fetch()
    reduce()
