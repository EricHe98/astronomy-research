"""Spectroscopic check on the absolute orbit and its missing line-of-sight component."""

import numpy as np
import pandas as pd
from calibrate import REF, YEAR, xy, read, scan


def fetch(which):
    from obtain import data, write, BENCH, TARGET, C

    s = data(BENCH if which == "standards" else [TARGET], "EPOCH_PARAMETERS_RVS_SINGLE")
    q = s["obs_time_rv"].values
    assert np.all((q > 1600) & (q < 3750))
    # Gaia clock in BJD(TCB) minus 2455197.5. TDB is offset by ~20 s.
    s["mjd"] = (
        q
        + 55197.0
        - 1.550519768e-8 * (q + 2455197.5 - 2443144.5003725)
        - 6.55e-5 / 86400
    )
    write(
        s[
            "source_id transit_id mjd rv_validity_flag radial_velocity radial_velocity_error rv_assumed_sb2 outlier_status".split()
        ],
        C / "rv-target" if which == "target" else "rv-" + which,
    )


def velocity(t, p, H, plx):
    # Relative orbit in east, north. The two mirror choices have opposite vz.
    a, v = np.linalg.eigh(H @ H.T)
    los = v[:, 0] * np.sqrt(max(0, a[1] - a[0]))
    return component(t, p, los, plx)


def component(t, p, los, plx):
    period, e, phase = p[:3]
    E = xy(t, period * YEAR, e, -2 * np.pi * phase)
    co = E[:, 0] + e
    si = E[:, 1] / np.sqrt(1 - e * e)
    dz = np.c_[-si, np.sqrt(1 - e * e) * co] @ los
    return dz * (2 * np.pi / period) / (1 - e * co) * 4.74047046 / plx


def get(tag):
    from calibrate import ROOT
    from obtain import C

    a = pd.read_csv(
        (C if tag == "target" else ROOT) / ("rv-" + tag + ".csv.gz"),
        dtype={"source_id": str, "transit_id": str},
    )
    return a[
        a.rv_validity_flag & a.radial_velocity.notna() & a.radial_velocity_error.gt(0)
    ].copy()


def center(d, v, floor=0.30):
    w = np.hypot(d.radial_velocity_error.to_numpy(), floor)
    z = d.radial_velocity.to_numpy() - v
    return (z - np.average(z, weights=1 / w**2)) / w


def check():
    a = get("standards")
    for sid, d in read("standards").groupby("source_id"):
        v = a[a.source_id == sid]
        _, P, e, m, plx, axis, inc, scatter = scan(d)[0]
        from calibrate import plate, phi, noise

        x = xy(d.mjd.values, P, e, m)
        h = phi(d)
        A = np.column_stack([plate(d), x * h[:, 0, None], x * h[:, 1, None]])
        w = noise(d)
        b = np.linalg.lstsq(A / w[:, None], d.al.to_numpy() / w, rcond=None)[0]
        pred = velocity(
            v.mjd.values, [P / YEAR, e, -m / (2 * np.pi)], b[5:].reshape(2, 2).T, b[4]
        )
        mag = np.linalg.lstsq(
            np.c_[np.ones(len(v)), pred], v.radial_velocity.values, rcond=None
        )[0]
        X = plate(d)
        rr = d.al.values - X @ np.linalg.lstsq(X, d.al.values, rcond=None)[0]
        ix = d.set_index("transit_id").assign(bend=rr).reindex(v.transit_id)
        rv = v.radial_velocity.values - pred * np.sign(mag[1])
        for j in [ix.bend]:
            mask = j.notna()
            z = np.polyfit(j[mask], rv[mask], 1)
            print(
                mask.sum(),
                z.round(3),
                np.corrcoef(j[mask], rv[mask])[1, 0].round(3),
                np.std(rv[mask] - np.polyval(z, j[mask])).round(4),
            )
        print(
            sid,
            len(v),
            mag.round(4),
            np.round(
                [
                    np.std(
                        center(v, i * pred)
                        * np.hypot(v.radial_velocity_error.values, 0.30)
                    )
                    for i in (0, -1, 1)
                ],
                3,
            ),
        )


def full():
    # The double-line series also gives a single-template alternative.
    from obtain import data, TARGET, write

    s = data([TARGET], "EPOCH_PARAMETERS_RVS_DOUBLE")
    single = get("target")
    t = s.obs_time_rv.values
    d = pd.DataFrame(
        dict(
            transit_id=s.transit_id,
            mjd=t
            + 55197
            - 1.550519768e-8 * (t + 2455197.5 - 2443144.5003725)
            - 6.55e-5 / 86400,
            radial_velocity=s.radial_velocity_single,
            radial_velocity_error=s.radial_velocity_single_error,
            va=s.radial_velocity_primary,
            vb=s.radial_velocity_secondary,
            swapped=s.is_reordered,
        )
    )
    assert (
        s.rv_single_validity_flag
        & s.rv_validity_flag_primary
        & s.rv_validity_flag_secondary
    ).all()
    v = pd.concat([d, single[d.columns[:4]]], ignore_index=True).sort_values("mjd")
    assert not v.transit_id.duplicated().any() and len(v) == 23
    return v


def spectra(d):
    from calibrate import ROOT, plate

    v = pd.read_csv(ROOT / "spectra.csv", dtype={"transit_id": str})
    x = plate(d)
    y = d.al.values
    # Free nuisance for slitless spectra. Use observed minus best straight track.
    v["bend"] = (
        d.set_index("transit_id")
        .assign(bend=y - x @ np.linalg.lstsq(x, y, rcond=None)[0])
        .reindex(v.transit_id)
        .bend.values
    )
    return v
