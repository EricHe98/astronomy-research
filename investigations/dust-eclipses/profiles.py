"""Broadening test on the faint images. Archive inputs only, no template training."""

import numpy as np
from crossings import vector


class Profiles:
    def __init__(self, path):
        from astropy.io import fits

        with fits.open(path) as h:
            self.grid = h["X"].data.copy()
            self.lsf = {
                (r["FOV"], r["ROW"], r["STRIP"]): r["PROFILE"].copy()
                for r in h["BASE"].data
                if r["KIND"] == "ccd"
            }
            self.corr = {(r["KIND"], r["ID"]): r["PROFILE"].copy() for r in h["CORR"].data}
            self.header = h[0].header
        assert len(self.lsf) >= 100

    def response(self, row, k, colour, dt):
        fov = 1 + ((int(row.transit_id) >> 15) & 3)
        a = self.header
        t = int(dt >= 2016.0) + int(dt >= 2017.3) + int(dt >= 2018.6)
        c = np.clip(colour, a["COL_MIN"] - a["COL_CLIP"], a["COL_MAX"] + a["COL_CLIP"])
        p = (
            self.lsf[fov, row.ccd_row, k]
            + self.corr["gate", "0"]
            + self.corr["time", str(t)]
            + (c - a["COL_C0"]) * self.corr["colour", "D"]
        )
        return p

    def extract(self, row, colour):
        # AF1 is binned differently. Use only ungated, complete AF2–9
        # strips, either summed over AC or already binned on board.
        n = vector(row.n_samp_al).astype(int)
        m = vector(row.n_samp_ac).astype(int)
        gates = vector(row.gates)
        acq = vector(row.ccd_acq_flags)
        af = vector(row.af19_samples)
        size = vector(row.sample_size_al)
        # OBMT lookup only selects a coarse mission epoch for the library.
        sec = ((int(row.transit_id) >> 17) & 0x3FFFFFFFFFF) * 0.0002048
        year = 2014.0 + (205.4375 + sec / 86400 - 1078.3795 / 4) / 365.25
        if sec < 1317 * 21600 or np.sum(n[1:] * m[1:]) != len(af):
            return
        if row.g_class == 2 and not (vector(row.shape_af) == 11).all():
            return
        off = 0
        for k in range(1, 10):
            count = n[k] * m[k]
            v = af[off : off + count]
            off += count
            if k < 2 or n[k] != 18 or gates[k] != 0 or acq[k] != 64 or not np.isfinite(v).all():
                continue
            if not 58 < size[k] < 60:
                continue
            raw = v.reshape(n[k], m[k]).sum(1)
            if not 4 <= raw.argmax() < 14:
                continue
            if (1 + ((int(row.transit_id) >> 15) & 3), row.ccd_row, k) not in self.lsf:
                continue
            p = self.response(row, k, colour, year)
            # Amplitude at low frequencies barely changes with pixel phase.
            # Subtract a constant wing level from both observation and model.
            al = (np.arange(18) - 8.5) * size[k]
            mod = np.interp(al, self.grid, p)

            def mtf(samples):
                b = samples - np.median(samples[[0, 1, 16, 17]])
                f = np.fft.rfft(b)
                return f[2:5] / f[0]

            ratio = mtf(raw) / mtf(mod)
            phase = np.angle(ratio[0] ** 2 * np.conj(ratio[2]))
            if np.isfinite(ratio).all():
                yield np.r_[k, size[k], phase, np.abs(ratio)]

    def transit(self, row, colour):
        b = np.array(list(self.extract(row, colour)))
        if len(b) < 3:
            return None
        return np.r_[len(b), np.median(b[:, 1:], axis=0)]


def shape_data(target, ast, z, folder):
    import requests
    from crossings import combine
    from obtain import data, query_file

    # Marquart, DOI 10.5281/zenodo.25374000, tar byte range of the faint LSF.
    root = folder / "priority"
    root.mkdir(exist_ok=True)
    path = root / "lsf.fits"
    if not path.exists():
        url = "https://zenodo.org/api/records/25374000/files/gaia_dr4_pairs_c85a558.tar/content"
        with requests.get(
            url, headers={"Range": "bytes=1533434880-1536163839"}, timeout=120, stream=True
        ) as r:
            if r.status_code != 206 or len(r.content) != 2727360:
                raise ValueError("LSF range unavailable")
            path.write_bytes(r.content)
    from hashlib import sha256

    assert (
        sha256(path.read_bytes()).hexdigest()
        == "4b63ab0fa31b4848b887c740d0ef63ccfe4111101315c137bae6f58615baa554"
    )
    pr = Profiles(path)
    refs_sql = """select top 150 source_id,ra,dec,phot_g_mean_mag,bp_rp,ruwe,ipd_frac_multi_peak,parallax,pmra,pmdec, distance(point('ICRS',ra,dec),point('ICRS',237.143382,28.156692)) as radius
from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',237.143382,28.156692,1.3))
and phot_g_mean_mag between 11.85 and 13.65 and bp_rp between 1.2 and 2.45 and ruwe<1.3 and ipd_frac_multi_peak=0 order by radius"""
    c = query_file(folder, "rcbref", refs_sql)
    t = c[(c.radius < 0.45) | (c.bp_rp >= 1.50)].sort_values("radius")
    ids = t.source_id.tolist()
    assert len(ids) == 16
    records = []
    # Reference and target epochs must both be barycentric JD(TCB) - 2400000.
    # Use the actual astrometric times instead of a transit-ID approximation.
    for i in range(0, len(ids), 4):
        if i % 8 == 0:
            epochs = data(ids[i : i + 8]).set_index(
                ["source_id", "transit_id"], verify_integrity=True
            )
        df = data(ids[i : i + 4], "EPOCH_IMAGE")
        for row in df.itertuples():
            if row.g_class not in (1, 2):
                continue
            j = ids.index(row.source_id)
            zz = pr.transit(row, t.iloc[j].bp_rp)
            if zz is None:
                continue
            record = epochs.loc[(row.source_id, row.transit_id)]
            date = (
                55197.5
                + (
                    np.nanmedian(vector(record.obs_time_tcb))
                    + record.obs_time_bary_corr
                )
                / 86400e9
            )
            assert np.isfinite(date)
            records.append(
                [
                    j,
                    date,
                    row.g_class,
                    ((int(row.transit_id) >> 15) & 3),
                    row.ccd_row,
                    t.iloc[j].phot_g_mean_mag,
                    t.iloc[j].bp_rp,
                    *zz,
                ]
            )
    x = combine(z, floor=0.5)
    im = data([target], "EPOCH_IMAGE")
    img = im.merge(ast[["transit_id", "obs_time_tcb", "obs_time_bary_corr"]], validate="one_to_one")
    assert len(img) == len(ast)
    out = []
    for row in img.itertuples():
        ts = vector(row.obs_time_tcb)
        if not np.isfinite(ts).any():
            continue
        dt = (np.nanmedian(ts) + row.obs_time_bary_corr) / 86400e9 + 55197.5
        j = np.argmin(abs(x[:, 0] - dt))
        if abs(x[j, 0] - dt) >= 1 / 1440 or row.g_class not in (1, 2):
            continue
        zz = pr.transit(row, x[j, 12] if np.isfinite(x[j, 12]) else 1.8)
        if zz is not None:
            out.append([j, row.g_class, row.ccd_row, *zz])
    return dict(
        images=np.array(sorted(out)),
        ref=np.round(np.array(sorted(records, key=lambda row: tuple(row[:5]))), 7),
        ref_ids=ids,
    )


def sky_mapper(g, z):
    # Match on time for the offline representation. The transit
    # identifiers agree in the parent table by construction.
    s = []
    for l in g.itertuples():
        t = (vector(l.obs_time_tcb) + l.obs_time_bary_corr) / 86400e9 + 55197.5
        if not np.any(np.isfinite(t)):
            continue
        j = np.argmin(abs(np.nanmedian(t) - z[:, 0]))
        assert abs(z[j, 0] - np.nanmedian(t)) < 1.0e-6
        h = z[j].copy()
        h[3:7] = [
            vector(l.centroid_pos_al)[0],
            vector(l.centroid_pos_error_al)[0],
            vector(l.colour_factor_al)[0],
            1,
        ]
        h[16] = vector(l.gates)[0]
        if np.all(np.isfinite(h[[1, 2, 3, 4, 5, 15, 16]])) and h[4] > 0:
            s.append(h)
    return np.array(sorted(s, key=lambda a: a[0]))
