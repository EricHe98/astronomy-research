"""Build or audit compact measurements. No request is made during offline replay."""

from hashlib import sha256
import numpy as np
import obtain, curve, pixels, palomar, forced
from obtain import CACHE, HERE

FILE = HERE / "observations.npz"
SEASONS = (31, 108, 109)


def digest(data):
    """Canonical order and types, independent of FITS and ZIP wrapper changes."""
    h = sha256()
    for key in sorted(data):
        a = np.asarray(data[key])
        h.update(repr((key, a.dtype.kind, a.dtype.itemsize, a.shape)).encode())
        a = a.astype(a.dtype.newbyteorder("<"), copy=True)
        if a.dtype.kind == "f":
            a[np.isnan(a)] = np.nan
        h.update(a.tobytes())
    return h.hexdigest()


def source_hash(p):
    from astropy.io import fits

    with fits.open(p) as hd:
        d = hd[1].data
        keep = (
            "TIME",
            "QUALITY",
            "FLUX",
            "POS_CORR1",
            "POS_CORR2",
            "PDCSAP_FLUX",
            "SAP_FLUX",
        )
        return digest({k: d[k] for k in keep if k in d.names})


def lighttime(starts):
    from astropy.time import Time
    from astropy.coordinates import SkyCoord, EarthLocation
    from astropy.utils import iers

    iers.conf.auto_download = False
    t = Time(
        2460977.5 + starts / 24,
        format="jd",
        scale="utc",
        location=EarthLocation.from_geocentric(0, 0, 0, unit="m"),
    )
    return np.rint(
        (
            (t.tdb + t.light_travel_time(SkyCoord(52.14049, -12.32935, unit="deg"))).jd
            - t.utc.jd
        )
        * 86400
    ).astype(int)


def space():
    from astropy.io import fits

    data = {"lc4": curve.read(4)}
    names = ["s04tp.fits"]
    for s in SEASONS:
        names.extend([f"s{s}lc.fits", f"s{s}tp.fits"])
        data[f"lc{s}"] = curve.read(s)
        data[f"sap{s}"] = curve.read(s, col="SAP_FLUX")
        with fits.open(CACHE / f"s{s}lc.fits") as h:
            a = h[1].data
            hdr = h[1].header
            med = [np.nanmedian(a[k]) for k in ("PDCSAP_FLUX", "SAP_FLUX")]
            data[f"stats{s}"] = np.array(
                [
                    len(a),
                    np.sum((a.QUALITY == 0) & np.isfinite(a.PDCSAP_FLUX)),
                    *med,
                    hdr["CROWDSAP"],
                    hdr["FLFRCSAP"],
                ]
            )
        if s > 31:
            data[f"relaxed{s}"] = curve.read(s, col="SAP_FLUX", scattered=True)
            data[f"fast{s}"] = curve.read(s, fast=True)
            names.append(f"s{s}fast.fits")
        for k, v in zip(
            ("time", "stamp", "xy", "mask"), pixels.pack_pixels(s), strict=True
        ):
            data[f"{k}{s}"] = v
        ids = obtain.roster(s)
        data[f"ids{s}"] = np.array(ids, dtype="int64")
        for i, tic in enumerate(ids):
            names.append(f"s{s}_{tic}lc.fits")
            data[f"c{s}_{i}"] = curve.read(s, tic)
    data["products"] = np.array(names)
    data["science_sha"] = np.array([source_hash(CACHE / n) for n in names])
    return data


def ground():
    rows, stars, pos = palomar.extract()
    return dict(forced=forced.reduce(), fields=rows, phot=stars, offset=pos)


def compare(rebuilt, ref):
    assert rebuilt.keys() == set(ref.files)
    for k, a in rebuilt.items():
        b = ref[k]
        if b.dtype.kind != "f":
            np.testing.assert_array_equal(a, b, err_msg=k)
        else:
            np.testing.assert_allclose(a, b, rtol=1e-7, atol=1e-8, err_msg=k)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--download",
        action="store_true",
        help="Retrieve missing products for a rebuild",
    )
    parser.add_argument("--output", help="Save to a new archive instead of comparing")
    args = parser.parse_args()
    if args.download:
        for s in (4, *SEASONS):
            obtain.acquire(s)
        palomar.acquire()
        forced.raw()
    from profiles import coverage25

    coverage25(lighttime)
    rebuilt = {**space(), **ground()}
    print("array digest", digest(rebuilt))
    if args.output:
        with open(args.output, "xb") as f:
            np.savez_compressed(f, **rebuilt)
    else:
        with np.load(FILE) as ref:
            compare(rebuilt, ref)
        print("Reproduced all archived measurements")
