"""Gaia scans in sky-registered spatial frequencies. Times approximate TCB MJD."""

import numpy as np

from archive import DAY0, HST, NOVA, field, gaia

K = np.arange(1, 6)
COL = ["id", "day", "pa", "cl", "fov", "row", "step", "n", "reason", "scatter", "flux"]
TRAIN = np.array([0, 3, 4, 7])


def vec(a):
    return np.fromstring(str(a).strip("()"), sep=",")


def date(tid):
    # Transit ID OBMT clock, adequate for expansion over hundreds of days.
    return (
        56863.4375
        - 1078.3795 / 4
        + ((int(tid) >> 17) & 0x3FFFFFFFFFF) * 0.0002048 / 86400
    )


def unit(a):
    return a / np.linalg.norm(a, axis=-1, keepdims=True)


def spatial(a, x, step):
    # Drop DC to remove any constant sky. sample_pos_al compensates the
    # sub-pixel offsets before combining the CCDs.
    return unit(a @ np.exp(2j * np.pi * np.outer(x, K) / (len(a) * step)))


def transit(r, idx):
    n = vec(r.n_samp_al).astype(int)
    m = vec(r.n_samp_ac).astype(int)
    acq = vec(r.ccd_acq_flags)
    proc = vec(r.ccd_proc_flags)
    gates = vec(r.gates)
    pos = vec(r.sample_pos_al)
    step = vec(r.sample_size_al)
    theta = vec(r.scan_pos_angle)
    samples = vec(r.af19_samples)
    cl = int(r.g_class)
    header = [
        idx,
        date(r.transit_id),
        np.nanmedian(theta) if np.isfinite(theta).any() else np.nan,
        cl,
        1 + ((int(r.transit_id) >> 15) & 3),
        int(r.ccd_row),
    ]

    def skip(code, kept=0):
        return np.r_[header, 0, kept, code, 0, 0, np.zeros(10)]

    if not 0 <= cl <= 3 or not np.isfinite(header[2]):
        return skip(1)
    if not np.all(n >= 0) or len(samples) != n[1:] @ m[1:]:
        return skip(2)
    if cl >= 2 and not np.all(vec(r.shape_af) == 11):
        return skip(3)
    strips = []
    widths = []
    flux = []
    j = n[1] * m[1]
    for i in range(2, 10):
        z = samples[j : j + n[i] * m[i]]
        j += len(z)
        # Full width, no gate, no edge/partial strips or saturation.
        if n[i] != (12 if cl == 3 else 18) or gates[i] != 0 or acq[i] != 64:
            continue
        if (int(proc[i]) & 256) or (int(proc[10 + i]) & 56):
            continue
        if not (58 < step[i] < 60 and np.isfinite(pos[i]) and np.isfinite(z).all()):
            continue
        a = z.reshape(n[i], m[i]).sum(axis=1)
        if np.ptp(a) <= 0:
            continue
        x = pos[i] + np.arange(len(a)) * step[i]
        strips.append(spatial(a, x, step[i]))
        widths.append(step[i])
        flux.append(np.sum(a - np.median(a[[0, -1]])))
    if len(strips) < 3:
        return skip(4, len(strips))
    v = np.stack(strips)
    center = np.median(v.real, 0) + 1j * np.median(v.imag, 0)
    scatter = np.median(np.linalg.norm(v - center, axis=1))
    c = unit(center)
    return np.r_[
        header,
        np.median(widths),
        len(v),
        5 if scatter > 0.20 else 0,
        scatter,
        np.median(flux),
        c.real,
        c.imag,
    ]


def table(key, nova=False):
    ids = [NOVA[key]] if nova else field(key).source_id.tolist()
    rows = []
    for start in range(0, len(ids), 4):
        a = gaia(ids[start : start + 4])
        assert a.transit_id.is_unique
        for r in a.itertuples():
            rows.append(
                (r.transit_id, transit(r, -1 if nova else ids.index(r.source_id)))
            )
    rows.sort(key=lambda z: (z[1][0], z[1][1]))
    return np.array([a for a, _ in rows]), np.round(np.stack([b for _, b in rows]), 7)


def decode(arr):
    d = {k: arr[:, i] for i, k in enumerate(COL)}
    d["v"] = arr[:, 11:16] + 1j * arr[:, 16:21]
    return d


def panel(key, arr, controls):
    a = decode(arr)
    b = decode(controls)
    a["age"] = (a["day"] - DAY0[key]) / (HST[key] - DAY0[key])
    a["len"] = a["step"] * np.where(a["cl"] == 3, 12, 18)
    a["valid"] = a["reason"] == 0
    a["main"] = a["valid"] & (a["age"] >= 0.4) & (a["age"] <= 1.5) & (a["cl"] != 3)
    train = (b["reason"] == 0) & np.isin(b["id"] % 8, TRAIN)
    lsf = np.zeros_like(a["v"])
    # Three independent window types, split by field of view.
    for cl in (1, 2, 3):
        for fov in (1, 2):
            sel = train & (np.maximum(b["cl"], 1) == cl) & (b["fov"] == fov)
            use = (np.maximum(a["cl"], 1) == cl) & (a["fov"] == fov)
            if not any(use):
                continue
            assert sel.sum() >= 10
            v = b["v"][sel]
            lsf[use] = unit(np.median(v.real, 0) + 1j * np.median(v.imag, 0))
    a["lsf"] = lsf
    return a
