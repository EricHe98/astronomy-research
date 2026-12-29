"""Rebuild the numerical handoff from the public archives. No raw FITS in Git."""

from pathlib import Path
import numpy as np
from astropy.io import fits
from obtain import POS, STAGE, MISSING, keys, path, check, digest
from positions import IDS, BENCH, get, comparison, controls, tap
from sky import transit
from velocities import series, projections, apogee, bridge
from spectra import spectral_packet
from dynamics import SYSTEMS, predict
from calibrate import kepler, blind, clock
from profiles import windows
from extract import extract
from injections import background
from ground import phot, sample
from compare import TARGET

ROOT = Path(__file__).resolve().parent
TABLES = (
    "gaia_source",
    "nss_two_body_orbit",
    "nss_two_body_orbit_supp",
    "nss_masses",
    "nss_masses_supp",
    "nss_multiple_orbits",
    "nss_acceleration_astro",
    "nss_acceleration_astro_supp",
    "nss_non_linear_spectro",
)


def catalogue():
    out = {}
    for name in TABLES:
        columns = (
            "source_id,bp_rp,ruwe,radial_velocity,rv_nb_transits,parallax,parallax_error,phot_g_mean_mag,ipd_frac_multi_peak"
            if name == "gaia_source"
            else "*"
        )
        df = tap(
            f"SELECT {columns} FROM gaiadr4.{name} WHERE source_id IN ({','.join(IDS.values())})"
        )
        assert set(df.source_id) <= set(IDS.values())
        out[name] = df.to_csv(index=False, lineterminator="\n")
    return out


def build():
    z = {}
    provenance = []
    for stage in STAGE:
        for key in keys(stage):
            if key not in MISSING:
                with fits.open(path(key)) as h:
                    check(h, key)
                    provenance.append((path(key).name, digest(h, key[1])))
    z["mast"] = np.asarray(provenance)
    z["ground"] = sample(phot())
    z["ground_total"] = len(phot())
    v = get(list(IDS.values()), "EPOCH_PARAMETERS_RVS_SINGLE")
    a = get(list(IDS.values()))
    for k, sid in IDS.items():
        print(k, flush=True)
        raw = kepler(k)[:, :2]
        z[f"k{k}"] = raw
        z[f"bls{k}"] = blind(*raw.T)
        r = predict(k, geometry=k == TARGET)
        z[f"orb{k}"] = r
        coef, _ = clock(raw, r[:, :5], SYSTEMS[k][0])
        z[f"coef{k}"] = coef
        vv = series(v[v.source_id == sid])
        aa = transit(a[a.source_id == sid])
        z[f"rv{k}"] = vv
        z[f"a{k}"] = aa
        rv, state = projections(k, vv, aa, coef)
        z[f"vel{k}"] = rv
        z[f"xy{k}"] = state
    events = []
    footprint = []
    for stage in STAGE:
        for k, m, s in keys(stage):
            if m == "K":
                continue
            data = extract(k, s)
            if data is None:
                footprint.append([k, s, 0, np.nan, np.nan, np.nan, np.nan])
                continue
            t, f, xy, clean, sky, det = data
            footprint.append([k, s, len(t), min(t), max(t), *det])
            r = z[f"orb{k}"][:, :5]
            coef = z[f"coef{k}"]
            if k == TARGET:
                blanks = list(background(data, r, coef, k))
                z[f"blank{s}"] = np.concatenate(
                    [
                        np.c_[x, y, np.full(len(x), i), np.full(len(x), dt)]
                        for i, (x, y, dt) in enumerate(blanks)
                    ]
                )
            # Include displaced phases to check the low-contrast comparison.
            if k == 6964043:
                z[f"full{s}"] = np.c_[t, f[:, 0]]
            for j, c, d, w, x, y, dt, ok, pix, xy, _ in windows(k, s, r, coef):
                i = len(events)
                b = r[abs(r[:, 0] - c).argmin(), 2]
                events.append([k, s, j, c, d, w, dt, int(ok), b, *xy])
                z[f"e{i}"] = np.column_stack((x, y))
                if k == TARGET and j == 0 and ok:
                    z[f"pix{i}"] = pix.astype("f4")
    z["events"] = np.array(events)
    z["footprint"] = np.array(footprint)
    z["visit_id"], apo = apogee()
    z.update(spectral_packet(apo))
    z["vis_velocity"] = bridge(apo, z[f"coef{TARGET}"])
    z["revised"] = predict(TARGET, geometry=True, mass_ratio=0.758)
    z["benchmark"] = transit(get([BENCH]))
    z.update(catalogue())
    field = comparison()
    f = controls()
    z["controls"] = f.to_csv(index=False, lineterminator="\n")
    for sid in f.source_id:
        z["c" + sid] = transit(field[field.source_id == sid])[:, :6]
    return z


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write",
        action="store_true",
        help="Replace committed evidence instead of comparing it",
    )
    args = parser.parse_args()
    z = build()
    dest = ROOT / "evidence.npz"
    if args.write:
        np.savez_compressed(dest, **z)
        print(dest, dest.stat().st_size)
    else:
        with np.load(dest) as truth:
            assert set(truth.files) == set(z)
            for name, value in z.items():
                if np.asarray(value).dtype.kind in "US":
                    np.testing.assert_array_equal(value, truth[name], err_msg=name)
                else:
                    np.testing.assert_allclose(
                        value, truth[name], atol=2e-7, rtol=1e-10, err_msg=name
                    )
        print("Archive rebuild matches.")
