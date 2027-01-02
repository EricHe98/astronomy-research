"""Publish just the measurements, predicted geometry, PSF cutouts and control medians."""

from archive import C, ROOT
import pandas as pd, numpy as np
import ground, geometry, hubble, scans
from astropy.time import Time


def pack(z):
    # An embedded text table preserves identifiers without Python pickles.
    return np.array(z.to_csv(index=False, lineterminator="\n"))


def unpack(s):
    import io

    return pd.read_csv(
        io.StringIO(s.item()),
        dtype={"transit_id": str, "observation_id": str},
    )


def plan(obs):
    g = obs[(obs.astrometric_outcome_ccd == 1) & (obs.al_pos_info == 2)].groupby(
        "transit_id"
    )
    return g.agg(
        t=("epoch_utc", "min"), pa=("position_angle_scan", "mean"), n=("epoch", "size")
    ).sort_values("t")


# Brown et al. (2010) Table 1. JD, viewing RA/Dec/distance from Horizons,
# measured east/north offsets in mas and quoted coordinate uncertainties.
BROWN = np.array(
    [
        [2453687.664, 144.04042286, -4.36038058, 47.8106969986, 206, -147, 3, 3],
        [2454040.369, 144.81722491, -4.73408880, 48.0751626283, 226, -111, 4, 3],
        [2454044.366, 144.84184450, -4.77043411, 48.0129993516, -258, -5, 1, 1],
        [2454051.579, 144.87288181, -4.83261714, 47.8977888279, -6, -243, 1, 1],
        [2454056.089, 144.88334041, -4.86895194, 47.8243931870, -36, 240, 1, 1],
        [2454066.146, 144.88145953, -4.94167604, 47.6596210288, 53, 240, 2, 1],
        [2454080.336, 144.82062105, -5.02161330, 47.4331097981, -30, -244, 1, 1],
        [2454416.293, 145.70482410, -5.30850845, 47.9677640031, -263, -24, 2, 5],
        [2454439.780, 145.69412228, -5.47634348, 47.5854372024, 245, 78, 3, 4],
    ]
)


def assemble():
    C.mkdir(exist_ok=True, parents=True)
    geometry.hst()
    h = hubble.source()
    meta, data = scans.dataset([617], "pm")
    keep, c = scans.calibrate()
    z = scans.target()
    t = plan(data).t.values + 2455197.5
    # Keep pre-outcome Horizons coordinates, so even the original planning bug can be replayed.
    pred = np.stack([geometry.query(n, t) for n in [920000617, 120000617]])
    cols = "source_id transit_id observation_id epoch epoch_utc ra dec position_angle_scan al_orbit_residual ra_orbit_residual dec_orbit_residual obs_rejected_by_fit astrometric_outcome_ccd al_pos_info x_gaia y_gaia z_gaia".split()
    k = keep[["mp", "transit_id", "jd", "n", "res"]]
    bench = c[
        "jd transit_id ra dec dist position_angle_scan res d0 d1 d2 d3 d4 d5".split()
    ]
    return dict(
        **h,
        brown=BROWN,
        meta=pack(meta),
        obs=pack(data[cols]),
        xy=z[["east", "north"]].values,
        ctrl=pack(k),
        orcus=pack(bench),
        planning=pred
    )


def positions():
    a = ground.select()
    # Frozen sample. If a service revises or withdraws a measurement, fail visibly.
    f = ROOT / "positions.csv.gz"
    if f.exists():
        ids = pd.read_csv(f, usecols=["obsid"]).obsid
        assert a.obsid.is_unique
        a = a.set_index("obsid", drop=False).loc[ids].reset_index(drop=True)
    x = ground.reference(a)
    return x.drop(columns=["jd", "date", "dx", "dy"])


def restore(f):
    x = pd.read_csv(f)
    x["jd"] = Time(list(x.obstime), format="isot", scale="utc").jd
    x["date"] = x.obstime.str[:10]
    x["dx"] = (x.ra - x.zra) * 3.6e6 * np.cos(np.deg2rad(x.zdec))
    x["dy"] = (x.dec - x.zdec) * 3.6e6
    return x


def rebuild():
    d = assemble()
    p = C / "positions.csv.gz"
    positions().to_csv(
        p, index=False, compression={"method": "gzip", "mtime": 0}, lineterminator="\n"
    )
    pd.testing.assert_frame_equal(
        restore(p), restore(ROOT / p.name), rtol=0, atol=1.0e-6
    )
    with np.load(ROOT / "evidence.npz") as ref:
        for key, v in d.items():
            if v.dtype.kind == "U":
                np.testing.assert_array_equal(v, ref[key])
            else:
                np.testing.assert_allclose(v, ref[key], rtol=0, atol=1e-7)
    print("Rebuilt all inputs in the cache and matched archived measurements")


if __name__ == "__main__":
    rebuild()
