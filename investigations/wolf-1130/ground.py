"""Revisit the two public MEarth series used for the LHS 1817 tidal estimate."""

from joint import ROOT, PERIODS, REF, velocity
import numpy as np
import gzip
from light import angle


def summarize():
    from obtain import C, download

    result = []
    for tel in [2, 6]:
        url = f"https://lweb.cfa.harvard.edu/MEarth/DR11/north2011-2022/lc/LSPMJ0605+6049_tel0{tel}_2011-2022.txt"
        p = download(C / f"tel{tel}.txt", url, {}, b"# telescope")
        assert "06052936+6049231" in p.read_text()
        a = np.loadtxt(p)
        assert len(a) == {2: 3649, 6: 3917}[tel]
        keep = (
            (a[:, 16] == 0)
            & (a[:, 2] > 0)
            & (a[:, 2] < 0.025)
            & (np.abs(a[:, 18]) < 0.1)
            & (a[:, 7] < 2.5)
        )
        t = a[:, 0] - 2400000.5
        phi = 2 * np.pi * ((t - REF) / PERIODS[3] - velocity(3)[0][1])
        # One constant and first two harmonics. Alternative explicit atmosphere terms.
        cols = np.c_[
            np.ones(len(t)),
            np.cos(phi),
            np.sin(phi),
            np.cos(2 * phi),
            np.sin(2 * phi),
            a[:, 17],
            a[:, 5] - 3,
            a[:, 7] - 1.5,
            a[:, 18] * (-1e3 * np.log(10) / 2.5),
            a[:, 1] * (-1e3 * np.log(10) / 2.5),
        ]
        sid = np.floor((t - 55743) / 365.25).astype(int)
        for night in np.unique(np.floor(t - 0.7)):
            k = keep & (np.floor(t - 0.7) == night)
            if not k.any():
                continue
            x = cols[k]
            # Per-night cross-products let the offline check remove whole nights.
            result.append(
                [
                    tel,
                    int(np.median(sid[k])),
                    int(night),
                    int(k.sum()),
                    *list((x.T @ x)[np.triu_indices(x.shape[1])]),
                ]
            )
    with gzip.GzipFile(str(ROOT / "nightly.csv.gz"), "wb", mtime=0) as f:
        np.savetxt(f, np.asarray(result), delimiter=",", fmt="%.12g")


def nights():
    a = np.loadtxt(ROOT / "nightly.csv.gz", delimiter=",")
    b = np.zeros((len(a), 10, 10))
    hi, lo = np.triu_indices(10)
    b[:, hi, lo] = b[:, lo, hi] = a[:, 4:]
    return a[:, :4], b


def lightfit(a, b, detrend=False):
    z = b.sum(axis=0)
    n, k = (8, 9) if detrend else (5, 8)

    def p(s):
        return np.linalg.lstsq(s[:n, :n], s[:n, k], rcond=None)[0][1:5]

    fit = p(z)
    freq = np.array([p(z - x) for x in b])
    jack = np.std(freq, axis=0) * np.sqrt(len(b) - 1)
    return np.r_[len(a), a[:, 3].sum(), fit, jack, angle(*fit[-2:])]


if __name__ == "__main__":
    summarize()
    a, b = nights()
    print("aggregate", lightfit(a, b), lightfit(a, b, True))
    for tel, year in np.unique(a[:, :2], axis=0):
        sub = (a[:, 0] == tel) & (a[:, 1] == year)
        if sub.sum() >= 3:
            print(tel, year, lightfit(a[sub], b[sub]).round(2))
