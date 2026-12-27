"""Numerical checks from the committed slices. No network on the default path."""

import sys
import numpy as np
import pandas as pd
from assess import HERE, results, morphology, save, maps


def run():
    if "--rebuild" in sys.argv:
        save()
        maps()
    d = results()
    if "--rebuild" in sys.argv:
        d.to_csv(HERE / "measurements.csv", index=False, float_format="%.8g")
    expected = pd.read_csv(HERE / "measurements.csv")
    assert list(expected.event) == list(d.event) and list(expected.status) == list(
        d.status
    )
    for key in d.columns.difference(["event", "status"]):
        np.testing.assert_allclose(
            d[key], expected[key], rtol=0.0001, atol=0.0003, equal_nan=True, err_msg=key
        )
    log = pd.read_csv(HERE / "rises.csv")
    c = pd.read_csv(HERE / "coverage.csv")
    assert len(c) == 48 and len(log) == 60 and c.masked.sum() == 2
    assert set(log[log.status == "gap"].sector) == {50}
    assert len(d[d.status == "train"]) == 7
    v = d[d.status == "holdout"]
    assert list(v.sector) == [81, 83] and ((v.late >= 20) & (v.late > v.pre)).all()
    assert (v.recovered == 256).all() and list(v["injected0.5"]) == [164, 103]
    assert (v.superhump > 80).all() and (v.orbit < 4).all()
    assert (v[["shift-0.15", "shift0.15"]].min(axis=1) > 55).all()
    assert (v[["side", "off-10", "off-5", "off5", "off10"]].max(axis=1) < 8).all()
    print(
        v[["sector", "pre", "first", "late", "p36", "p36err", "risepct", "peakpct"]]
        .round(3)
        .to_string(index=False)
    )
    m = morphology().set_index("event")
    assert (m.loc[v.event, "central"] > 0.94).all()
    print(
        m.loc[
            log[
                log.sector.isin([81, 83, 85])
                & log.name.eq("kl")
                & log.event.isin(m.index)
            ].event
        ].round(3)
    )
    g = pd.read_csv(HERE / "ground.csv.gz")
    for e in log[
        (log.name == "kl") & log.status.isin(["holdout", "review"]) & log.sector.ge(81)
    ].itertuples():
        z = g[(g.name == "kl") & (abs(g.t - e.time) < 3.35)]
        assert z.mag.min() < 17 and z.mag.max() > 18
        print(e.sector, list(zip(z.filtercode, z.mag.round(2))))
    if "--figure" in sys.argv or "--rebuild" in sys.argv:
        from figure import draw

        draw()
    print("Offline checks passed")


if __name__ == "__main__":
    run()
