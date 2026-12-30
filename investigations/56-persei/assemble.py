"""Build small derived ledgers from public products. Raw archives stay in the ignored cache."""

import numpy as np
import pandas as pd
from calibrate import read, ROOT
from obtain import TARGET, data, compress
import split, velocity, hermes, hip, hubble, tides


def csv(frame, name):
    frame.to_csv(ROOT / name, index=False, float_format="%.12g", lineterminator="\n")


def positions():
    d = data([TARGET])
    assert np.allclose(d.ra0, 66.15634966210636, atol=1e-9, rtol=0)
    assert np.allclose(d.dec0, 33.959365022887816, atol=1e-9, rtol=0)
    df = pd.concat([compress(d, k).assign(partition=k) for k in ("early", "late")])
    assert len(df) == 50 and df.transit_id.is_unique
    csv(df, "positions.csv")


def reductions():
    import aliases

    v = velocity.full()
    csv(v, "spectra.csv")
    f, _, v = split.prepare()
    t = split.trial(f, v)
    widths = aliases.shape(f)
    d = pd.concat([read("early"), read("late")])
    v["angle"] = d.set_index("transit_id").reindex(v.transit_id).angle.values
    v["single_shift"] = split.single(f)[:, 0]
    v["separation"] = t[:, 2]
    v["frozen16"] = abs(split.line(v.mjd.values, split.FROZEN[0]))
    v["catalogue6"] = t[:, 3]
    v["curvature"] = widths[0]
    csv(v, "spectra.csv")
    # Keep continuum-normalized line depressions from the metal-line region;
    # no error spectra, calibration payload or source files in the repository.
    x = 846 + 0.025 * np.arange(f.shape[1])
    ok = (x > 846.30) & (x < 869.70)
    for rest in (850.035, 854.444, 866.452):
        ok &= abs(x - rest) > 0.51
    return dict(pixels=np.flatnonzero(ok), absorption=(1.0 - f[:, ok]).astype("f8"))


def rebuild():
    positions()
    velocity.fetch("target")
    v = reductions()
    hip.summary()
    tides.download()
    hubble.products(["2001"], ROOT / "reserve")
    c = hermes.cc()
    np.savez_compressed(ROOT / "profiles.npz", hermes=c, **v)


if __name__ == "__main__":
    rebuild()
