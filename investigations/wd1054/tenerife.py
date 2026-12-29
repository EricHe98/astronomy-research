"""Retrospective timing check on Korth et al. (2026), Fig B.1. No plot stored."""

import hashlib
import io
import re
import sys

import numpy as np

from aliases import RIVALS
from clock import F, TAU, phase, unit, wrap
from ground import fit, reduce

SOURCE = "https://arxiv.org/pdf/2603.07677v1"
DIGEST = "8884b51c526cb1e4d4dbf8d84487639263884f8094476531a5e8ad17cdf12336"


def panels(pdf):
    """Read size-independent vector centers and check the independent error-bar paths."""
    from pypdf import PdfReader

    assert hashlib.sha256(pdf).hexdigest() == DIGEST
    page = PdfReader(io.BytesIO(pdf)).pages[-1]
    s = page["/Resources"]["/XObject"]["/Im8"].get_data().decode("latin1")
    days = np.array(re.findall(r"ime - (\d+) \[BJD\]", s), int) - 2459000
    np.testing.assert_array_equal(days, [969, 971, 1378, 1379, 1380, 1381])
    ticks = np.array(re.findall(
        r"([\d.]+) ([\d.]+) m\n[\d.]+ [\d.]+ l\n\nB\nq\n[^\n]+\nBT\n[^\n]+\n[^\n]+\n\[ \(([\d.]+)\)",
        s), float)
    xt = np.split(ticks[ticks[:, 2] < .8], [4, 8, 11, 14, 17])
    yt = np.split(ticks[ticks[:, 2] >= .8], 2)
    bars = np.array(re.findall(r"([\d.]+) ([\d.]+) m\n([\d.]+) ([\d.]+) l\n\nS", s), float)
    mid = bars[bars[:, 0] == bars[:, 2]].reshape(-1, 2, 2).mean(axis=1)

    for j, day in enumerate(days):
        x, _, u = xt[j].T
        _, y, v = yt[j // 3].T
        tx, fy = np.polyfit(x, u, 1), np.polyfit(y, v, 1)
        assert max(abs(np.polyval(tx, x) - u)) * 86400 < .001
        assert max(abs(np.polyval(fy, y) - v)) < 1e-6
        # Each panel starts a fresh translation chain for w, then g/r/i/z residuals.
        dots = re.findall(rf"1 0 0 1 ([-.\d]+) ([-.\d]+) cm /M{5*j} Do", s)
        xy = np.cumsum(np.array(dots, float), axis=0)
        assert len(xy) == [76, 72, 67, 77, 67, 26][j]
        assert all((abs(mid - p).max(axis=1) < 1e-6).sum() == 1 for p in xy)
        t = day + np.polyval(tx, xy[:, 0])
        assert np.all((np.diff(t)*86400 > 180) & (np.diff(t)*86400 < 191))
        yield t, 1 - np.polyval(fy, xy[:, 1])


def residual(t, a, degree=2):
    x = np.vander((t - t.mean()) * 24, degree + 1)
    return a - x @ np.linalg.lstsq(x, a, rcond=None)[0]


def summarize(pdf):
    meta, normal, overlaps = [], [], []
    with np.load("sinistro.npz") as ledger:
        curves = [reduce(ledger, j) for j in range(9)]
    for t, y in panels(pdf):
        width = np.median(np.diff(t))
        noise = 1.4826 * np.median(abs(np.diff(y) - np.median(np.diff(y)))) / np.sqrt(2)
        meta.append([len(t), t[0], t[-1], width * 86400, noise])
        blocks = []
        for freq, degree in [(f, 2) for f, _ in RIVALS] + [(F, 1)]:
            a = np.column_stack([unit(t*freq) * np.sinc(width*freq), y])
            z = residual(t, a, degree) / noise
            blocks.append(z.T @ z)
        normal.append(blocks)
        # Post hoc. Match identical bins on the target and all eight control stars.
        if 1378 < t[0] < 1380:
            masks = [abs(u[:, 0, None] - t) < width / 2 for u in curves]
            keep = np.all([m.sum(axis=0) >= 2 for m in masks], axis=0)
            st = t[keep]
            vals = [u[:, 1] @ m[:, keep] / m[:, keep].sum(axis=0)
                    for m, u in zip(masks, curves, strict=True)]
            a = np.column_stack([y[keep], *vals])
            x = np.column_stack([np.vander((st-st.mean())*24, 3), unit(F*st)])
            z = a - x @ np.linalg.lstsq(x, a, rcond=None)[0]
            overlaps.append([len(st), *(z**2).sum(axis=0), *(z[:, 0] @ z[:, 1:])])
    return dict(info=np.array(meta), normal=np.array(normal), overlap=np.array(overlaps))


def wave(data, nights, k=0):
    # Last column of the Gram matrix represents loss, first two are cos and sin.
    gram = data["normal"][nights, k]
    whole = gram.sum(axis=0)
    inv = np.linalg.inv(whole[:2, :2])
    z = inv @ whole[:2, 2]
    r = np.r_[-z, 1.]
    n = len(gram)
    dof = data["info"][nights, 0].sum() - (2 if k == 4 else 3)*n - 2
    formal = np.sqrt(max(1, r @ whole @ r / dof) * np.linalg.norm(inv, 2))
    grouped = 0 if n == 1 else np.linalg.norm((gram @ r)[:, :2] @ inv, 2)*np.sqrt(n/(n-1))
    return np.linalg.norm(z)*1000, max(formal, grouped)*1000, phase(z)



def check(lco):
    with np.load("tenerife.npz") as ledger:
        data = dict(ledger)
    info, pairs = data["info"], data["overlap"]
    np.testing.assert_array_equal(info[:, 0], [76, 72, 67, 77, 67, 26])
    print("MuSCAT2: bin counts, dates, spacing in s, noise", info.round(5))
    jan, mar = [0, 1], [2, 3, 4, 5]
    for ix in [jan, mar]:
        u = wave(data, ix)
        diffs = [wrap(wave(data, ix, k)[2] - ph) for k, (_, ph) in enumerate(RIVALS)]
        print("ppt, error, phase / fixed residuals", np.round(u, 5), np.round(diffs, 5))
        print("linear baseline", np.round(wave(data, ix, 4), 5))
        print("delete night", np.round([wave(data, [j for j in ix if j != i]) for i in ix], 5))
    np.testing.assert_allclose(u, [3.84352, .62429, -.19597], atol=1e-5)
    np.testing.assert_allclose(diffs, [.46910, .18719, -.30299, -.29788], atol=.0001)
    delta = wrap(u[2] - fit(lco[lco[:, 5] == 2])["ph"])
    print("MuSCAT2 minus March LCO, cycles", delta, "margin, s", (.125-delta)*86400/F)
    assert u[0] > 3*u[1] and abs(delta) < .125 < abs(diffs[2])
    for dt in (69.2, 90., 159.2):
        shifts = np.array([-dt, dt])/86400
        gap = wrap(delta + F * shifts)
        miss = wrap(diffs[2] + RIVALS[2][0] * shifts)
        print("clock ± s, LCO and runner-up", dt, gap.round(4), miss.round(4))
        assert min(abs(gap)) < .125 < max(abs(gap)) and min(abs(miss)) > .125

    # Post hoc: common intervals, without searching for an offset.
    use = np.any([(lco[:, 0] >= t0) & (lco[:, 0] <= t1) for t0, t1 in info[2:4, 1:3]], axis=0)
    ref = fit(lco[use])
    print("March overlapping nights / remaining nights", wave(data, [2, 3]), wave(data, [4, 5]))
    print("Sinistro in common intervals", ref["n"], ref["ph"], ref["amp"] / ref["err"])
    assert ref["n"] == 320 and abs(wrap(ref["ph"] - wave(data, [2, 3])[2])) < .001
    for row in [*pairs, pairs.sum(axis=0)]:
        corr = row[11:] / np.sqrt(row[1] * row[2:11])
        print("matched bins, correlations (target first)", int(row[0]), corr.round(4))
    assert row[0] == 126 and abs(corr[0] - .66882) < .0001 and max(abs(corr[1:])) < .214


if __name__ == "__main__":
    if sys.argv[1:] == ["--source"]:
        import requests

        r = requests.get(SOURCE, timeout=90)
        r.raise_for_status()
        built = summarize(r.content)
        with np.load("tenerife.npz") as saved:
            for key, value in built.items():
                np.testing.assert_allclose(value, saved[key], rtol=1e-8, atol=1e-9)
        print("Korth et al. vector extraction matches all six summaries.")
    elif len(sys.argv) > 1:
        raise SystemExit("usage: python3 tenerife.py [--source]")
    with np.load("sinistro.npz") as d:
        check(reduce(d))
