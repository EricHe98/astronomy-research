"""Verify the Pinwheel measurements without an archive cache or network."""

import argparse

import compare as c
import measure as m
import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def verify(path="observations.npz", details=False, table=None, figure=None):
    with np.load(path, allow_pickle=False) as data:
        z = dict(data)
    assert len(set(zip(z["visits"][:, 0], z["transit"]))) == 1415
    d, field, refs = c.visits(z)
    a = d[d.wr == 155]
    period, power = m.benchmark(a.t, a.g)
    assert abs(2 * period - 1.64124) < 1e-4 and power > 0.95
    assert len(z["field"]) == 516 and abs(field["rp"]).max() < 0.031
    stars = c.ledger(d)
    wc = stars[(stars.WR > 0) & ~stars.WR.isin([104, 155])]
    assert len(wc) == 14 and wc.contrast.min() > 0.07
    print("CQ Cep half-period, explained fraction", period, power)
    print("Field stars", field)
    target = d[d.wr == 104]
    q = c.grouped(target)
    r = m.evaluate(q)
    assert len(target) == 58 and target.rp.count() == 53 and target.bp.count() == 55
    blends, contaminants = z["crowding"].T
    assert all("4069167263106869632" in b for b in blends)
    extra = (blends != "(4069167263106869632)") | (contaminants != "")
    assert extra.sum() == 4
    print("No extra sources", m.evaluate(c.grouped(target[~extra]))["slope"])
    assert r["n"] == 30 and r["early"] == 16 and r["hits"] == 4
    np.testing.assert_allclose(
        [r[k] for k in ["slope", "jack", "bottom", "top", "b0", "b1", "loss", "constant"]],
        [-0.44203, 0.04132, -0.46538, -0.42446, -0.44254, -0.53258, 0.13503, 0.15247],
        atol=1e-5,
    )
    assert r["loss"] < r["constant"] and c.signed_groups(q) == (8, 256)
    print("Gaia primary", pd.Series(r).round(6).to_string())
    print(
        "Cycle signs",
        c.signed_groups(q),
        "G<12, G>=13",
        q.loc[q.g < 12, "rp"].median(),
        q.loc[q.g >= 13, "rp"].median(),
    )
    assert np.isclose(q.loc[q.g >= 13, "rp"].median(), 0.04859, atol=0.00001)
    assert np.isclose(q.loc[q.g < 12, "rp"].median(), 0.10587, atol=0.00001)
    pairs = c.matched(z, d, refs["rp"])
    print("Matched directions", pairs.round(5).to_string(index=False))
    assert np.isclose(c.WL[8], 971.10617, atol=1e-5)
    np.testing.assert_allclose(c.angle_test(q)[:5], [-4.138, .737, 13.469, 4.665, .984], atol=.001)
    assert ((target.flag.astype(int) & (1<<13)) != 0).all()
    np.testing.assert_allclose(pairs.dust, [.03967,.06400], atol=.00001)
    np.testing.assert_allclose(pairs.binary, pairs.faint)
    # New wavelengths from these same transits, not independent observations.
    np.testing.assert_allclose(pairs.blue, [.28693, .33074], atol=1e-5)
    np.testing.assert_allclose(pairs.corrected_min, [.19244, .30292], atol=1e-5)
    np.testing.assert_allclose(pairs.extinction_power, [4.761, 4.627], atol=.001)
    budget = c.dust_budget(pairs)
    for temp, beta, power, blue in [
        (970, 0, [2.158, 2.239], [.251, .323]),
        (1200, 0, [.271, .281], [.274, .345]),
        (970, 2, [.174, .180], [.264, .335]),
    ]:
        model = budget[(budget["T"] == temp) & (budget.beta == beta)]
        np.testing.assert_allclose(model.Ldust_Lstar, power, atol=.001)
        np.testing.assert_allclose(model.predicted, blue, atol=.001)
    if details:
        print("Retrospective colour and luminosity budget", budget.round(4).to_string(index=False))
    assert (pairs.min_delta > 0.05).all()
    assert (pairs.faint < pairs.screen_lo).all()
    assert (pairs.bright < pairs.fixed).all()
    f, n = c.spectra(z)
    assert list(f.band.value_counts().sort_index()) == [70, 102]
    assert len(set(f.key)) == 172 and len(n) == 28 and len(z["asas"]) == 617
    assert int(z["asas"][:, -1].sum()) == 610
    assert f["clip"].sum() == 2 and f.loc[f["clip"] > 0, "key"].item() == "LR.20050710.27707.fits"
    combined = list(c.historical(n))
    print("Keck and ASAS", combined)
    np.testing.assert_allclose(
        [x[1:4] for x in combined], [[9, -0.13333, 0.74354], [8, -0.52381, 0.19663]], atol=1e-5
    )
    a = n[n.night.isin(["20030801", "20030824"])]
    ratio = lambda v: v.iloc[1] / v.iloc[0]
    geom = c.slit(f)
    print("August PA scale separation shift EW", geom)
    np.testing.assert_allclose(
        geom[:, 2:], [[3.097, 0.314, 10.498], [0.894, 0.037, 133.410]], atol=0.001
    )
    assert min(ratio(a[k]) for k in ("ew", "alt", "narrow", "wide")) > 12
    print("Required position shift if dilution alone", geom[0, 2] * (1 - 1 / ratio(a.ew)))
    slit_test = c.dilution(z, f)
    print("Simulated and measured slit shifts", slit_test.round(3))
    assert slit_test[:, 2].min() > 2 and slit_test[:, 3].max() < 0.33
    assert np.isfinite(n.clean).all()
    assert n.V.count() == 18 and n["number"].sum() > 18
    assert np.isclose(a.hjd.diff().iloc[-1], 22.896, atol=0.002)
    if details:
        print(stars.round(4).to_string(index=False))
        print(
            n[["night", "band", "n", "hjd", "ew", "low", "high", "clean", "V", "lag", "number"]]
            .round(3)
            .to_string(index=False)
        )
        for b, h in n.groupby("band"):
            for label in ["V", "large", "week", "day", "all617"]:
                g = c.clusters(h, label)
                print(
                    b,
                    label,
                    len(g),
                    dict(
                        (k, round(float(spearmanr(g[k], g[label]).statistic), 4))
                        for k in ("ew", "alt", "narrow", "wide", "clean")
                    ),
                )
        phase = ((q.t - m.T0) / m.P) % 1
        print("Deep phases", np.round(phase[q.g >= 13].to_numpy(), 4))
        for mid in (0, 0.5):
            window = q[abs((phase - mid + 0.5) % 1 - 0.5) < 0.15]
            print(mid, len(window), window.g.median(), window.rp.median())
        print("BP", m.evaluate(q, "bp"))
        for idx, cut in enumerate((
            q[q.offset < -7],
            q[q.offset > 0],
            q[q.g < 13],
            q[~q.cycle.isin([33, 34])],
            c.grouped(target[target.flag == 15360]),
            c.grouped(target[target.flag == 15488]),
        )):
            print("Sensitivity", pd.Series(m.evaluate(cut, common=r["contrast"] if idx < 2 else None)).round(5).to_dict())
        for shift in [False, True]:
            res = c.overlap_null(z, d, refs["rp"], shift)
            print(
                "Screen sensitivity, shifted=",
                shift,
                res.groupby(["power", res.field > 0])[["extreme", "n"]].sum(),
            )
            print(res.groupby("wr")[["extreme", "n"]].sum().to_string())
            assert (res.extreme.sum(), res.n.sum()) == ((176,14248) if shift else (0,14256))
        totals = np.zeros((3, 2), int)
        for w in (53, 76, 81, 103, 117, 119, 121):
            h = d[(d.wr == w) & d.g.notna()]
            out = m.run_injections(z["rp"][h.index].astype(float), refs["rp"], h.t.to_numpy())
            print(w, out)
            totals += np.array([i[:2] for i in out.values()])
        print("Injection counts", totals)
        assert totals.tolist() == [[1792, 19], [1792, 1792], [1792, 1792]]
    if table:
        n[
            [
                "night",
                "band",
                "n",
                "hjd",
                "ew",
                "low",
                "high",
                "narrow",
                "wide",
                "alt",
                "clean",
                "dx7",
                "dx10",
                "dx13",
                "V",
                "number",
                "lag",
                "day",
                "week",
                "large",
                "all617",
            ]
        ].to_csv(table, index=False, float_format="%.5f", lineterminator="\n")
    if figure:
        from chart import draw

        draw(figure, z, q, r, pairs, f, n)
    print("PASS • 30 Gaia groups, 172 Keck exposures, 28 nights, 18 matched nights")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--details", action="store_true")
    p.add_argument("--table")
    p.add_argument("--figure")
    args = p.parse_args()
    verify(**vars(args))
