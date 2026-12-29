"""Numerical checks from the committed slices. No network on the default path."""

import sys
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from assess import fast_check, HERE, results, morphology, save, maps


def rebuild():
    from fetch import C
    if not (C/"kl-fast-83.fits").exists() or not all(any(C.glob(name+"_*.fits")) for name in ("kl","in","zt")):
        raise SystemExit("No complete raw cache. Run python3 fetch.py before --rebuild, or omit --rebuild for offline verification.")
    # Compare every new product with the committed reference before using it.
    # Neither a successful rebuild nor a failed comparison changes the references.
    with TemporaryDirectory() as tmp:
        dest = Path(tmp)
        save(dest)
        maps(dest)
        for name in ["coverage.csv", "rises.csv", "images.csv", "wave.csv",
                     "events.csv.gz", "ground.csv.gz"]:
            def ordered(root):
                data = pd.read_csv(root / name)
                keys = [k for k in ("name","sector","event","kind","t","filtercode") if k in data]
                return data.sort_values(keys, kind="stable").reset_index(drop=True)
            pd.testing.assert_frame_equal(ordered(dest), ordered(HERE), check_exact=False,
                                          atol=1e-8, rtol=1e-8, obj=name)
        return results(dest)


def run():
    d = rebuild() if "--rebuild" in sys.argv else results()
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
    assert log.status.isin(['screen','gap']).sum() == 46
    assert set(log[log.status == "gap"].sector) == {50}
    assert len(d[d.status == "train"]) == 7
    v = d[d.status == "holdout"]
    assert list(v.sector) == [81, 83] and ((v.late >= 20) & (v.late > v.pre)).all()
    assert (v.recovered == 256).all() and list(v["injected0.5"]) == [164, 103]
    assert (v.fraction053 == 0).all() and list(v.first053)==[174,176]
    diff=d.peakpct-d.risepct
    np.testing.assert_allclose([diff[d.t85_h.round(1)<=9].median(),diff[d.t85_h.round(1)>=12.6].median()],[-.069,3.266],atol=.001)
    np.testing.assert_allclose(d.corner_risepct.dropna(),[3.917],atol=.002)
    np.testing.assert_allclose(d.sap_peakpct.dropna(),[5.335],atol=.002)
    np.testing.assert_allclose(v.first_shift, [23.812,19.793], atol=.002)
    assert d.plateau_first.count()==11 and (d.plateau_first>=20).sum()==10
    assert (d.loc[d.status=="holdout","plateau_first"]>60).all()
    indexed = d.set_index("event")
    np.testing.assert_allclose(indexed.loc["kl85_36302",["late","corner_late"]].astype(float),
                               [18.29,22.03],atol=.01)
    assert abs(indexed.loc["zt83_35653","sap_first"]-22.03)<.01
    data = pd.read_csv(HERE / "events.csv.gz")
    hours = 24*(data.query("event=='kl83_35777' and kind=='ffi'").t.to_numpy()
                -log.set_index("event").loc["kl83_35777","time"])
    early = hours[(hours>=0)&(hours<18)]
    assert len(early)==230
    j = np.diff(early).argmax()
    np.testing.assert_allclose(early[j:j+2],[7.58,12.85],atol=.005)
    e = log.query("event == 'kl83_35777'").iloc[0]
    shape, gap, pieces = fast_check(data.query("event == @e.event and kind == 'fast'"), e)
    np.testing.assert_allclose([shape[k] for k in ("risepct", "riseerr", "peakpct", "peakerr")],
                               [4.277, 1.502, 5.637, .427], atol=.003)
    np.testing.assert_allclose(gap, [7.618, 12.773], atol=.001)
    np.testing.assert_allclose(pieces, [[1359, 1.092, 1.450], [935, 5.773, 1.360],
                                       [3197, 5.637, .457]], atol=.003)
    print("S83 fast SAP before gap, after gap, plateau (N, %, block error)", pieces.round(3))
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
    if "--figure" in sys.argv:
        from figure import draw

        draw()
    print("Offline checks passed")


if __name__ == "__main__":
    run()
