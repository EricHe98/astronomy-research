"""Read FITS clocks, apply spacecraft and Earth light time, fold to uniform phase bins."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import get_body_barycentric
from astropy.io import fits
from astropy.time import Time
from scipy.interpolate import CubicSpline

from obtain import C, rows
from verify import B, optical

RA, DEC = 121.59563339554, 15.45861172208  # Gaia DR3 654879021108862464
ra, dec = np.radians([RA, DEC])
UNIT = np.array([np.cos(ra) * np.cos(dec), np.sin(ra) * np.cos(dec), np.sin(dec)])
C_MS = 299792458.0


def reference(a):
    assert a["TIMESYS"] == "TT" and a["TIMEUNIT"] == "s"
    return a["MJDREF"] if "MJDREF" in a else a["MJDREFI"] + a["MJDREFF"]


def clock(ref, orbits):
    # Light travel from geocenter and satellite to SSB projected along line of sight.
    parts = []
    for f in orbits:
        if f.name.endswith("ROS.ASC.gz"):
            import gzip

            with gzip.open(f, "rt") as stream:
                lines = stream.read().splitlines()
            loc = [i for i, l in enumerate(lines) if l.split()[:1] == ["260"]]
            days = np.array([float(lines[i].split()[3]) for i in loc])
            xyz = np.array(
                [[float(lines[i + 1][j : j + 11]) for j in (3, 14, 25)] for i in loc]
            )
            assert np.all(
                (np.linalg.norm(xyz, axis=1) > 6300)
                & (np.linalg.norm(xyz, axis=1) < 150000)
            )
            t = (Time(51544.0, days, format="mjd", scale="utc").tt.mjd - ref) * 86400
            parts.append(np.column_stack([t, xyz @ UNIT * 1000 / C_MS]))
            continue
        with fits.open(f) as h:
            a = h[1].header
            d = h[1].data
            assert abs(ref - reference(a)) < 1e-9 and a["TUNIT2"] == "m"
            t = d["TIME"] + a.get("TIMEZERO", 0)
            xyz = np.array([d[k] for k in "XYZ"])
            parts.append(np.column_stack([t, UNIT @ xyz / C_MS]))
    z = np.vstack(parts)
    seconds, ix = np.unique(z[:, 0], return_index=True)
    orb = CubicSpline(seconds, z[ix, 1])

    def correct(x):
        assert x.min() >= seconds[0] - 120 and x.max() <= seconds[-1] + 120
        grid = np.linspace(x.min() - 1, x.max() + 1, max(5, int(np.ptp(x) / 240) + 2))
        tt = Time(ref, grid / 86400, format="mjd", scale="tt")
        tdb = tt.tdb
        rel = ((tdb.jd1 - tt.jd1) + (tdb.jd2 - tt.jd2)) * 86400
        earth = UNIT @ get_body_barycentric("earth", tdb).xyz.to_value(u.m) / C_MS
        return (ref - 55849) * 86400 + x + orb(x) + CubicSpline(grid, earth + rel)(x)

    return correct


def sky(d, a):
    # Tangent-plane offsets (the field used is <1 arcmin).
    def offset(k, coord, scale):
        j = next(
            i for i in range(1, a["TFIELDS"] + 1) if a["TTYPE" + str(i)].upper() == k
        )
        return 3600 * (
            (d[k].astype(float) - a[f"TCRPX{j}"]) * a[f"TCDLT{j}"]
            + (a[f"TCRVL{j}"] - coord) * scale
        )

    east = offset("X", RA, np.cos(dec))
    north = offset("Y", DEC, 1)
    if a["DATAMODE"].startswith("CC"):
        # CC collapses the second dimension at the assumed target row.
        angle = np.deg2rad(a["ROLL_NOM"])
        return np.abs(east * np.cos(angle) + north * np.sin(angle))
    return np.hypot(east, north)


def reduce_one(obs, wide=False):
    keys = json.loads((C / f"{obs}.json").read_text())
    orbit = [C / Path(k).name for k in keys if "orb" in k or "ROS.ASC" in k]
    (event,) = [C / Path(k).name for k in keys if "evt" in k or "PIEVLI" in k]
    inst = (
        "NICER"
        if event.name.startswith("ni")
        else ("ACIS" if event.name.startswith("acis") else "HRC")
    )
    if event.suffix == ".FTZ":
        inst = "pn"
    with fits.open(event, memmap=False) as h:
        a = h["EVENTS"].header
        assert (inst == "pn" or a["CLOCKAPP"]) and a["TIMEREF"] == "LOCAL"
        tab = h["EVENTS"].data
        g = (
            h["STDGTI04"]
            if inst == "pn"
            else (h["GTI", 7] if inst == "ACIS" else h["GTI"])
        )
        gti = np.array([g.data["START"], g.data["STOP"]]).T + g.header.get(
            "TIMEZERO", 0
        )
        if inst == "NICER":
            s = tab["PI"]
            src = (s >= 30) & (s < 100) if wide else (s >= 25) & (s < 70)
            sub = s < 40
            det = tab["DET_ID"] < 34
            bkg = (s >= 150) & (s < 600)
        elif inst == "pn":
            mask = (
                (tab["PATTERN"] <= 4)
                & (tab["FLAG"] == 0)
                & (tab["PI"] >= 250)
                & (tab["PI"] < 700)
            )
            tab = tab[mask]
            r = sky(tab, a)
            src = r < 25
            assert np.all(tab["CCDNR"][src] == 4)
            bkg = (r > 50) & (r < 90) & (tab["CCDNR"] == 4)
            sub = tab["PI"] < 400
            det = r < 12
        else:
            r = sky(tab, a)
            src = r < 3
            bkg = (r > 8) & (r < 20)
            if inst == "ACIS":
                # Soft cut suppresses the particle background along the collapsed CC strip.
                good = (tab["ccd_id"] == 7) & (tab["energy"] < 1000)
                src &= good
                bkg &= good
            sub = r < 1.5
            det = tab["TIME"] < np.mean([gti[0, 0], gti[-1, 1]])
        use = src | bkg
        t = tab["TIME"][use].astype(float) + a.get("TIMEZERO", 0)
        group = np.array([src[use], bkg[use], sub[use] & src[use], det[use] & src[use]])
        ref = reference(a)
        tz = a.get("TIMEZERO", 0)
    assert np.all(gti[:, 1] >= gti[:, 0])
    corr = clock(ref, orbit)
    gti = corr(gti.ravel()).reshape(-1, 2)
    t = corr(t)
    keep = np.searchsorted(gti.ravel(), t, side="right") % 2 == 1
    assert keep.mean() > 0.99
    return inst, t[keep], group[:, keep], gti, tz


def unbinned_moment(t, gti):
    """First harmonic weighted by the exposure density at each photon's phase."""
    phi = optical(t) % 1
    density = np.zeros(len(t))
    for a, b in gti:
        start, end = optical(np.array([a, b]))
        # Number of integers k such that start <= phi+k < end.
        density += (np.ceil(end - phi) - np.ceil(start - phi)) * (b - a) / (end - start)
    assert len(t) > 0 and np.all(density > 0)
    z = np.sum(np.exp(2j * np.pi * phi) / density)
    return len(t), z.real, z.imag


def long_gtis(visits):
    """Retrospective sensitivity to the band, GTI length and phase binning."""
    from verify import P

    nicer = visits[(visits.instrument == "NICER") & (visits.counts > 0)].sort_values("bmjd")
    out = []
    for _, g in nicer.groupby((nicer.bmjd.diff() > 30).cumsum()):
        times, intervals = [], []
        for obs in g.obs:
            _, t, group, gt, _ = reduce_one(obs, wide=True)
            intervals.append(gt[np.diff(gt).ravel() > P])
            times.append(t[group[0]])
        gti = np.vstack(intervals)
        assert np.all(np.diff(gti.ravel()) >= 0)
        t = np.hstack(times)
        keep = np.searchsorted(gti.ravel(), t, side="right") % 2 == 1
        out.append([g.bmjd.min(), *unbinned_moment(t[keep], gti)])
    return np.array(out)


def dwell(gti):
    # Exact exposure in phase bins up to a constant phase speed per GTI.
    a, b = optical(gti).T

    def cumulative(x):
        return np.floor(x)[:, None] + np.clip((x % 1)[:, None] * B - np.arange(B), 0, 1)

    m = b > a
    return (
        (cumulative(b[m]) - cumulative(a[m]))
        * ((gti[m, 1] - gti[m, 0]) / (B * (b[m] - a[m])))[:, None]
    ).sum(0)


def quiet_gti(t, group, gti):
    # Prespecified before validation, prompted by a large TRAINING hard-band flare.
    # Split each GTI into equal pieces no longer than ~64 s. Leave <8 s untested.
    bkg = np.sort(t[group[1]])
    parts = []
    for a, b in gti:
        edges = np.linspace(a, b, max(1, int(np.ceil((b - a) / 64))) + 1)
        ok = (np.diff(np.searchsorted(bkg, edges)) <= 2 * np.diff(edges)) | (
            np.diff(edges) < 8
        )
        parts.extend(np.column_stack([edges[:-1], edges[1:]])[ok])
    return np.asarray(parts).reshape(-1, 2)


def bins(obs, outdir):
    inst, t, group, gti, tz = reduce_one(obs)
    hist = np.array(
        [np.histogram(optical(t[m]) % 1, bins=B, range=(0, 1))[0] for m in group]
    )
    length = np.diff(gti).ravel()
    mid = np.average(gti.mean(1), weights=length) / 86400 + 55849
    exp = dwell(gti)
    np.testing.assert_allclose(exp.sum(), length.sum(), rtol=1e-7)
    print(obs, inst, round(mid, 2), int(exp.sum()), *hist.sum(1), flush=True)
    if inst == "NICER":
        quiet = quiet_gti(t, group, gti)
        good = np.searchsorted(quiet.ravel(), t, side="right") % 2 == 1
        extra = np.vstack(
            [
                dwell(quiet),
                *[
                    np.histogram(optical(t[m & good]) % 1, bins=B, range=(0, 1))[0]
                    for m in group[:2]
                ],
            ]
        )
    else:
        extra = np.vstack([exp, hist[:2]])
    if obs == 3547010101:
        # Fixed 50 s blocks composed of ten 5 s bins. Omit ragged edges.
        blocks = []
        for a, b in gti:
            for x in np.arange(a, b - 50, 50):
                blocks.append(
                    [
                        x,
                        *np.histogram(t[group[0]], np.arange(11) * 5 + x)[0],
                        *np.histogram(t[group[1]], np.arange(11) * 5 + x)[0],
                    ]
                )
        np.savetxt(
            outdir / "benchmark.csv",
            np.array(blocks),
            fmt=["%.5f"] + ["%d"] * 20,
            delimiter=",",
        )
    return {
        "inst": inst,
        "mid": mid,
        "exp": exp,
        "hist": hist,
        "tz": tz,
        "extra": extra,
    }


def assemble(late=False, xmm=False, check=False):
    outdir = C / "rebuilt" if check else Path(".")
    outdir.mkdir(parents=True, exist_ok=True)
    if check:
        late = xmm = True
    allrows = rows(False)
    if late:
        allrows = pd.concat([allrows, rows(True)])
    if xmm:
        from obtain import pn_rows

        allrows = pd.concat(
            [allrows, pn_rows().rename(columns={"pn_time": "exposure"})]
        )
    out = []
    result = {}
    for r in allrows.itertuples():
        obs = str(r.datalinkid) if isinstance(r.datalinkid, str) else int(r.datalinkid)
        info = {
            "obs": obs,
            "utc_mjd": round(r.time, 7),
            "catalog_s": round(r.exposure, 3),
        }
        if r.exposure <= 0:
            out.append(dict(**info, instrument="NICER", counts=0))
            continue
        if check:
            import hashlib

            for key, digest in json.loads((C / f"{obs}.json").read_text()).items():
                with (C / Path(key).name).open("rb") as stream:
                    assert hashlib.file_digest(stream, "sha256").hexdigest() == digest
        data = bins(obs, outdir)
        result[str(obs)] = np.vstack(
            [data["exp"].round(7), data["hist"], data["extra"].round(7)]
        )
        out.append(
            dict(
                **info,
                instrument=str(data["inst"]),
                bmjd=round(float(data["mid"]), 8),
                timezero=float(data["tz"]),
                counts=int(data["hist"][0].sum()),
                files=json.dumps(
                    json.loads((C / f"{obs}.json").read_text()),
                    sort_keys=True,
                    separators=(",", ":"),
                ),
            )
        )
    pd.DataFrame(out).to_csv(outdir / "visits.csv", index=False, lineterminator="\n")
    result["nicer_long"] = long_gtis(pd.DataFrame(out))
    np.savez_compressed(outdir / "folds.npz", **result)
    if check:
        pd.testing.assert_frame_equal(
            pd.read_csv("visits.csv", dtype={"obs": str}),
            pd.read_csv(outdir / "visits.csv", dtype={"obs": str}),
        )
        np.testing.assert_allclose(
            np.loadtxt("benchmark.csv", delimiter=","),
            np.loadtxt(outdir / "benchmark.csv", delimiter=","),
            rtol=0,
            atol=2e-5,
        )
        with np.load("folds.npz") as ref:
            assert set(ref.files) == set(result)
            for key in ref.files:
                np.testing.assert_allclose(ref[key], result[key], rtol=0, atol=2e-6)
        print("All X-ray inputs and phase products agree.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--late", action="store_true")
    ap.add_argument("--xmm", action="store_true")
    ap.add_argument("--check", action="store_true")
    assemble(**vars(ap.parse_args()))
