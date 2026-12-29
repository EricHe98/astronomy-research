"""Assemble the training ledger only. Time is BJD(TDB) minus 2400000.5."""

import numpy as np
import pandas as pd
from obtain import C, gaia, ztf


def prepare():
    a = gaia().merge(gaia(True), on="transit_id", validate="1:1")

    def parse(key):
        return np.array([np.fromstring(v[1:-1], sep=",") for v in a[key]])

    flags = parse("phot_ccd_proc_flags_x").astype(int)[:, 1:10]
    t, y = parse("af_obs_time"), parse("af_flux")
    print("AF", y.shape, "finite", np.isfinite(y).sum(), "bit7", ((flags & 128) > 0).sum())
    m = np.isfinite(y + t)
    w = np.where(m, parse("af_flux_error") ** -2, 0)
    w /= w.sum(axis=1)[:, None]
    assert (m.sum(axis=1) == a.g_n_obs).all()
    np.testing.assert_allclose(np.nansum(w * y, axis=1), a.g_flux, rtol=1e-7)
    a["wt"] = [",".join(f"{v:.8f}" for v in row[use]) for row, use in zip(w, m)]
    a["flagged"] = ((flags & 128) > 0).any(axis=1)
    print("nAF vs G", np.unique(m.sum(axis=1) - a.g_n_obs, return_counts=True))
    print(
        "unweighted flux mismatch",
        np.abs(np.nanmean(np.where(m, y, np.nan), axis=1) / a.g_flux - 1).max(),
    )
    print(
        "timing s",
        np.percentile(
            (np.nanmean(np.where(m, t, np.nan), axis=1) - a.g_obs_time) * 86400, [0, 50, 100]
        ),
    )
    a["id"] = a.transit_id.astype(str)
    a["dt"] = [
        ",".join(f"{v:.5f}" for v in row[use])
        for row, use in zip((t - a.g_obs_time.to_numpy()[:, None]) * 86400, m)
    ]
    b = ztf("J0526")
    b["id"] = b.expid.astype(str)
    b["dt"] = b["wt"] = ""
    b["flagged"] = False
    keys = [
        "id",
        "oid",
        "filtercode",
        "t",
        "exptime",
        "mag",
        "magerr",
        "clean",
        "dt",
        "wt",
        "flagged",
    ]
    d = pd.concat([a[keys + ["g_obs_time"]], b[keys + ["mjd", "hjd"]]]).sort_values("t")
    # Preserve the archive values without changing the frozen fitting columns.
    for key in ("g_obs_time", "mjd", "hjd"):
        d[key] = d[key].map(lambda x: format(x, ".17g") if np.isfinite(x) else "")
    d.to_csv(C / "train.csv", index=False, float_format="%.15g")
    print(d.groupby(["filtercode", "clean"]).size())


if __name__ == "__main__":
    prepare()
