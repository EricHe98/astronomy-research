"""One image profile per good AF2–9 CCD. Preserve unaveraged spectra of the calibrators for injections."""

import numpy as np
import pandas as pd
from obtain import vector, fetch, controls, data, TARGET, BENCH, ROOT


def strips(row):
    n, m = (vector(z).astype(int) for z in (row.n_samp_al, row.n_samp_ac))
    gates = vector(row.gates)
    acq = vector(row.ccd_acq_flags)
    width = vector(row.sample_size_al)
    af = vector(row.af19_samples)
    if sum(n[1:] * m[1:]) != len(af):
        return
    off = 0
    for k in range(1, 10):
        count = n[k] * m[k]
        x = af[off : off + count]
        off += count
        if (
            k < 2
            or n[k] != 18
            or acq[k] != 64
            or not 58 < width[k] < 60
            or not np.isfinite(x).all()
        ):
            continue
        z = x.reshape(n[k], m[k]).sum(1)
        if not 4 <= np.argmax(z) < 14:
            continue
        z = z - np.median(z[[0, 1, 16, 17]])
        if z.sum() <= 0:
            continue
        yield k, gates[k], width[k], z / z.sum()


def process(ids, reference=False):
    if reference:
        # Control stars calibrate image shape only.
        a = pd.DataFrame(columns=["transit_id", "source_id"])
        p, img = data(ids, "EPOCH_PHOTOMETRY"), data(ids, "EPOCH_IMAGE")
    else:
        a, p, img = fetch(ids)
    assert (
        a.transit_id.is_unique and p.transit_id.is_unique and img.transit_id.is_unique
    )
    a = a.set_index("transit_id", drop=False)
    p = p.set_index("transit_id")
    scans = []
    pixels = []
    for r in img.itertuples():
        tid = r.transit_id
        if tid not in p.index:
            continue
        f = p.loc[tid]
        assert r.source_id == f.source_id
        if not (f.g_n_obs >= 3 and f.g_flux_over_error >= 10 and np.isfinite(f.g_mag)):
            continue
        tt = f.g_obs_time + 55197.0
        theta = vector(r.scan_pos_angle)[2:]
        if not np.isfinite(tt) or np.isfinite(theta).sum() < 3:
            continue
        ast = [np.nan] * 7
        if tid in a.index:
            h = a.loc[tid]
            assert r.source_id == h.source_id
            y = vector(h.centroid_pos_al)
            err = vector(h.centroid_pos_error_al)
            cf = vector(h.colour_factor_al)
            ok = np.isfinite(y + err + cf + h.parallax_factor_al) & (err > 0)
            ok[:2] = False
            if ok.sum() >= 3:
                m = np.median(y[ok])
                std = max(np.median(err[ok]), 1.4826 * np.median(abs(y[ok] - m)))
                sig = 1.2533 * std / np.sqrt(ok.sum())
                ast = [
                    h.parallax_factor_al,
                    m,
                    sig,
                    np.median(cf[ok]),
                    h.nu_eff_used_in_astrometry,
                    int(h.multipeak),
                    int(h.blended),
                ]
        bp_rp = (
            f.bp_mag - f.rp_mag
            if min(f.bp_flux_over_error, f.rp_flux_over_error) > 5
            else np.nan
        )
        z = list(strips(r))
        scans.append(
            [
                tid,
                r.source_id,
                tt,
                np.nanmedian(theta),
                f.g_mag,
                bp_rp,
                *ast,
                r.g_class,
                r.ccd_row,
                ((int(tid) >> 15) & 3),
                len(z),
                f.g_flux_over_error,
            ]
        )
        for k, g, w, b in z:
            pixels.append([tid, k, g, w, *b])
    sc = pd.DataFrame(
        scans,
        columns="tid sid mjd pa mag color plx al err cf nu multi blend cls row fov n sn".split(),
    )
    px = pd.DataFrame(
        pixels, columns=["tid", "strip", "gate", "width"] + [f"p{i}" for i in range(18)]
    )
    audit = pd.DataFrame(
        {
            k: d.source_id.value_counts()
            for k, d in [("ast", a), ("phot", p), ("image", img)]
        }
    )
    # Multiple on-board identifiers for the same passage do not give another visit.
    sc = sc.sort_values(["sid", "mjd"])
    sc["event"] = ((sc.sid != sc.sid.shift()) | (sc.mjd.diff() > 1 / 1440)).cumsum()
    sc = (
        sc.sort_values(["n", "sn"], ascending=False)
        .drop_duplicates("event")
        .sort_values(["sid", "mjd"])
    )
    return sc.drop(columns=["event"]), px[px.tid.isin(sc.tid)], audit


def gather(groups, reference=False):
    return tuple(
        pd.concat(p, ignore_index=i != 2)
        for i, p in enumerate(zip(*(process(ids, reference) for ids in groups)))
    )
