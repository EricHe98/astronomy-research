"""Offline scientific replay. No network, archive tree or reference writes by default."""

import io
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose as close

from calibrate import controls, inject
from history import by_year, pool, regress, sampling, summary, waveform
from mapping import (
    SEPT,
    VISITS,
    comparable,
    difference,
    gradient,
    joint,
    ledger,
    no_blends,
    nuisance,
    prediction,
    shifted,
    translation,
)
from ratio import FE, central, compute, data, moments, rebin, reliable
from spatial import contrasts, setup
from test import assemble, estimate, nightly


def publication(d, s, pdf):
    # Optional, requires local arXiv full text only for this provenance check.
    import re

    from pypdf import PdfReader

    x = " ".join(" ".join(p.extract_text() for p in PdfReader(pdf).pages).split())
    ratios = re.findall(
        r"\b(o[a-z0-9]{8})\s+((?:\d\.\d\d\s+){6}\d\.\d\d)\b",
        x[x.rfind("Table 2. STIS") :],
    )
    print("rows in Dupree Table 2", len(ratios))
    assert len(ratios) == 29
    rows = d[central(d)]
    assert set(rows.id) == {j[0] for j in ratios}
    old = np.array([np.fromstring(dict(ratios)[k], sep=" ") for k in rows.id])
    y = compute(s[central(d)])[1]
    print(
        "correlation",
        [
            round(float(np.corrcoef(xj, yj)[0, 1]), 4)
            for xj, yj in zip(np.log(old).T, y.T, strict=True)
        ],
    )
    print("median absolute difference", np.median(abs(np.exp(y) - old), axis=0))


def verify():
    d, s = data()
    assert d.id.is_unique and d.file_sha256.str.fullmatch(r"[a-f0-9]{64}").all()
    assert d["sample"].value_counts().to_dict() == {
        "hst": 209,
        "older": 38,
        "ori": 311,
        "gcru": 46,
        "tau": 105,
    }
    c = central(d)
    assert c.sum() == 29
    recovery = moments(d[c], compute(s[c])[1])
    close(recovery.iloc[0][["high", "low"]], [0.76767, 0.49091], atol=1e-5)
    g, y = rebin(d, s)
    ref = moments(g, y).log_diff.to_numpy()[FE].mean()
    assert len(g) == 28
    close(ref, 0.42746, atol=1e-5)
    ctrl = controls(d, s)
    close(ctrl.scatter, [0.48371, 0.11877, 0.34398, 0.15963], atol=1e-5)
    recover = inject(d, s)
    close(recover.high_minus_low.to_numpy()[2::3], [0.245, 0.410, 0.403], atol=0.0006)
    assert abs(recover.high_minus_low.to_numpy()[::3]).max() < 0.012
    print("Strip contrast", ref, "\n", ctrl, "\n", recover.round(4))
    m = assemble(d, s)
    u = m[m["sample"] == "ori"]
    assert u.day.nunique() == 182 and reliable(u).sum() == 298 and u.good.sum() == 46
    for cut, counts in zip(
        (
            u.exposure < 400,
            (u.exposure >= 400) & (u.exposure < 2100),
            u.exposure >= 2100,
        ),
        [(163, 1), (21, 13), (85, 6)],
        strict=True,
    ):
        h = u[cut & (u.aperture == "LARGE")]
        assert (len(h), h.good.sum()) == counts
    dates = nightly(u[u.primary])
    z = estimate(dates)
    assert (
        u.primary.sum() == 15
        and len(dates) == 12
        and u.loc[u.primary & (u.window != 0), "day"].nunique() == 6
    )
    assert (z["extreme"], z["total"]) == (11, 32) and np.isnan(z["jk"])
    close(z["cycles"], [0.17669, -0.05754], atol=1e-5)
    q, f = sampling(d, s)
    assert len(q) == 152 and q.day.nunique() == 138
    levels, err = summary(pool(q, f))
    close(levels, [0.124925, 0.066323, 0.095624], atol=1e-5)
    close(err, [0.154908, 0.092257, 0.09015], atol=1e-5)
    b = waveform(d, s)
    close(
        [
            regress(by_year(q, f), b, trend=j, pulsation=p)[0]
            for j, p in [(False, None), (True, 420.0)]
        ],
        [0.341, 0.036],
        atol=0.001,
    )
    print("Frozen", z, "pooled", levels, err)

    a, sp, fe = setup(d, s)
    table = ledger(a)
    assert len(table) == 43
    buf = table.to_csv(index=False, float_format="%.7g", lineterminator="\n")
    if "--export" in sys.argv:
        Path("visits.csv").write_text(buf, encoding="utf8", newline="\n")
    pd.testing.assert_frame_equal(
        pd.read_csv(io.StringIO(buf)), pd.read_csv("visits.csv"), rtol=2e-6, atol=1e-7
    )
    h = a[a.visit.isin(SEPT) & (a.mas.abs() == 50)]
    assert (h.exposure == 606).all() and h.comment.eq("").all()
    assert (np.sign(h.mas) == np.sign(h.north)).all() and (
        np.sign(h.mas) == -np.sign(h.east)
    ).all()
    assert (abs(np.hypot(h.north, h.east) - 50) < 0.01).all()
    x = contrasts(a, 25).loc[VISITS]
    # The predicted Mg k directions failed at every visit. The carbon test failed too.
    close(x.k, [0.1493, 0.060, -0.185, -0.13968, -0.10275], atol=0.0008)
    close(x.carbon, [-0.026, 0.453, -0.013, 0.053, 0.143], atol=0.0008)
    t = contrasts(a, 50).loc[VISITS]
    close(t.iron, [0.197, 0.280, -0.279, -0.140, -0.039], atol=0.0006)
    close(t.k, [0.187, 0.074, -0.287, -0.289, -0.257], atol=0.0008)
    close(
        np.exp(t.loc[SEPT, ["iron", "k"]]),
        [[1.218, 1.206], [0.870, 0.749]],
        atol=0.0006,
    )
    print(
        "NW minus SE at 25 and 50 mas\n",
        x[["iron", "k", "carbon"]].round(4),
        "\n",
        t.round(4),
    )
    pairs = gradient(a, 50)
    assert comparable(pairs) == (53, 21, 5)
    assert comparable(pairs, axial=True) == (94, 36, 13)
    fe_sept = pairs.loc[[SEPT[0], "oevc05", SEPT[1]], "iron"].to_numpy()
    close(fe_sept[:2] - fe_sept[-1], [0.337, 0.395], atol=0.0006)
    # These are illustrative projected distances, not an orbit fit.
    projected = 52.32 * np.sin(2 * np.pi * pairs.loc[SEPT, "phase"])
    close(projected.to_numpy(), [28, 16], atol=0.6)
    print("Illustrative SE offsets (mas)", projected.round(2).to_dict())
    e = difference(a, sp, fe)
    close(
        np.hypot(e.xs(50, level=1), e.xs(-50, level=1)).loc[SEPT],
        [[0.0188, 0.0289], [0.0191, 0.0267]],
        atol=0.0003,
    )
    for visit, sign in zip(SEPT, [1, -1], strict=True):
        for field in ["iron", "k"]:
            w = shifted(a, visit, field)
            print(visit, field, "light centre, adjusted, extrema", w.round(4))
            assert np.all(w[1:] * sign > 0)
    assert (translation(a, sp, fe) * np.array([1, 1, -1, -1])[:, None] > 0).all()
    wide, tight, tied = joint(a, sp, fe)
    print("Joint centre and wavelength grid: 2019 Fe/k, 2025 Fe/k", wide, tight)
    print("Minimum 2019 minus 2025 contrast for repeated errors (Fe, k)", tied)
    close(
        wide,
        [[-0.095, 0.480], [0.090, 0.187], [-0.445, 0.247], [-0.307, -0.197]],
        atol=0.0006,
    )
    close(
        tight,
        [[0.121, 0.276], [0.148, 0.187], [-0.217, -0.024], [-0.296, -0.252]],
        atol=0.0006,
    )
    close(tied, [0.183, 0.287], atol=0.0006)
    close(no_blends(a, sp), [0.265, -0.246], atol=0.001)
    sim, mx = nuisance(a, sp)
    close(sim, [-0.093, 0.003, 0.097], atol=0.001)
    print("Common shape stress test", sim, mx)
    assert mx < 0.2
    for rad, score, count in [(25, [0.162, 0.123], 8), (50, [0.273, 0.186], 12)]:
        g = gradient(a, rad)
        t, rmse, slope, se, k, n = prediction(g)
        assert len(t) == 31 and (k, n) == (count, 1024)
        close(rmse, score, atol=0.0006)
        print(rad, "blocked prediction", rmse, slope, se, k, n)
        other = g[~g.date.str[:4].isin(["2019", "2025"])]
        for term in ["k", "kint", "h", "carbon"]:
            for w in (g, other):
                use, scores, *info = prediction(w.assign(k=w[term]))
                print(term, len(use), scores.round(4), info[-2:])
                assert (
                    scores[1] < scores[0] if term != "carbon" else scores[1] > scores[0]
                )
    if "--paper" in sys.argv:
        publication(d, s, sys.argv[sys.argv.index("--paper") + 1])
    print(
        "PASS: 709 spectra, failed historical and spatial predictions, September gradients and full-season checks"
    )


if __name__ == "__main__":
    verify()
