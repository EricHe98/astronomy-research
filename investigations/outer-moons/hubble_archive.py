"""Optional Hubble extraction. The narrow offline packet also fixes the image crops.
Run from the investigation directory after the DE440s download in obtain.py.
"""

import hashlib
import io

import numpy as np
import requests
from astropy import units as u
from astropy.coordinates import EarthLocation
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from astropy.wcs import WCS
from jplephem.spk import SPK
from motion import AU
from obtain import C, tap


def fetch(folder, name, url):
    path = folder / name
    if not path.exists():
        r = requests.get(url, timeout=120)
        r.raise_for_status()
        if not r.content.startswith(b"SIMPLE  "):
            raise ValueError(name)
        path.write_bytes(r.content)
    return path


def horizons(folder, t):
    """JPL HST relative to Earth, in ICRF km and seconds. Use the same timestamps on replay."""
    data = []
    for group in np.array_split(t, 6):
        args = {
            "COMMAND": "-48",
            "OBJ_DATA": "YES",
            "MAKE_EPHEM": "YES",
            "EPHEM_TYPE": "VECTORS",
            "CENTER": "500@399",
            "REF_PLANE": "FRAME",
            "REF_SYSTEM": "ICRF",
            "OUT_UNITS": "KM-S",
            "VEC_TABLE": "2",
            "VEC_CORR": "NONE",
            "CSV_FORMAT": "YES",
            "VEC_LABELS": "NO",
        }
        params = {k: f"'{v}'" for k, v in args.items()}
        params.update(format="text", TLIST=" ".join(f"'{d:.10f}'" for d in group.ravel()))
        path = folder / ("hst-" + hashlib.sha256(params["TLIST"].encode()).hexdigest()[:16] + ".txt")
        if not path.exists():
            r = requests.get("https://ssd.jpl.nasa.gov/api/horizons.api", params=params, timeout=60)
            r.raise_for_status()
            assert "$$SOE" in r.text and "Hubble Space Telescope" in r.text
            path.write_bytes(r.content)
        text = path.read_text().split("$$SOE")[1].split("$$EOE")[0]
        data.append(np.loadtxt(io.StringIO(text), delimiter=",", usecols=[0, 2, 3, 4, 5, 6, 7]))
    pv = np.vstack(data).reshape(-1, 4, 7)
    np.testing.assert_allclose(pv[:, :, 0], t, atol=1e-8, rtol=0)
    return pv[:, :, 1:]


def library(folder, tag):
    """Four samples per pixel. Read the primary cube directly (non-standard FITS padding)."""
    camera = "IR" if tag in ("F110W", "F160W") else "UV"
    name = f"PSFSTD_WFC3{camera}_{tag}.fits"
    url = "https://www.stsci.edu/files/live/sites/www/files/home/hst/instrumentation/wfc3/data-analysis/psf/_documents/"
    raw = fetch(folder, name, url + name).read_bytes()
    h = fits.Header.fromstring(raw[:2880])
    nx, ny = h["NXPSFS"], h["NYPSFS"]
    a = np.frombuffer(raw, dtype=">f4", offset=2880, count=nx * ny * 101**2).reshape(ny, nx, 101, 101)
    assert a.shape[:2] == ((3, 3) if camera == "IR" else (8, 7))
    # All UVIS stamps are in the first detector cell of chip 2. Retain the four corners.
    return np.rint(
        a[: 3 if camera == "IR" else 2, : 3 if camera == "IR" else 2, 18:83, 18:83] * 1e6
    ).astype("i4")


def optical_stamps(folder):
    """Same-filter 27 September companion check. No absolute reference stars here."""
    tags = ["ibjb03" + suffix for suffix in ("fhq", "fjq", "foq", "fpq")]
    centers = [(279, 245), (281, 247), (284, 240), (287, 242)]
    times, frames, stamps = [], [], []
    for tag, (x, y) in zip(tags, centers):
        name = tag + "_flc.fits"
        with fits.open(
            fetch(
                folder,
                name,
                "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HST/product/" + name,
            )
        ) as f:
            h = f[0].header
            assert h["TARGNAME"] == "174567" and h["PROPOSID"] == 12237 and h["FILTER"] == "F606W"
            assert f[1].header["CCDCHIP"] == 2 and h["EXPFLAG"] == "NORMAL"
            times.append(Time((h["EXPSTART"] + h["EXPEND"]) / 2, format="mjd", scale="utc").tdb.jd)
            w = WCS(f[1].header, f)
            ij = np.array([[x, y]])
            ctr = w.all_pix2world(ij, 0)[0]
            jac = np.vstack(
                [w.all_pix2world(ij + d, 0) - w.all_pix2world(ij - d, 0) for d in np.eye(2) / 2]
            )
            jac *= np.array([np.cos(np.deg2rad(ctr[1])), 1]) * 3.6e6
            frames.append(
                np.r_[ctr, jac.ravel(), x + 1 - f[1].header["LTV1"], y + 1 - f[1].header["LTV2"]]
            )
            stamps.append(np.stack([f[i].data[y - 5 : y + 6, x - 5 : x + 6] for i in (1, 2, 3)]))
    return {
        "opt_t": np.array(times),
        "opt_frame": np.array(frames),
        "opt_tags": np.array(tags),
        "opt_data": np.array(stamps, dtype="f4"),
    }


def ground_inputs(kernel, source=None):
    iers.conf.auto_download = False
    if source is None:
        req = requests.get(
            "https://data.minorplanetcenter.net/api/get-obs",
            json={"desigs": ["174567"], "output_format": ["ADES_DF"]},
            timeout=80,
        )
        req.raise_for_status()
        source = req.json()[0]["ADES_DF"]
    rows = sorted(
        [r for r in source if r["stn"] == "F51" and r["mode"] == "CCD" and r["obstime"] < "2018"],
        key=lambda r: r["obstime"],
    )
    assert len(rows) == 164 and {str(r["permid"]) for r in rows} == {"174567"}
    obs = Time([r["obstime"].removesuffix("Z") for r in rows], format="isot", scale="utc")
    # MPC ObsCodes F51. These are geocentric radii, not latitude.
    a = np.deg2rad(203.74409)
    site = EarthLocation.from_geocentric(
        *(6378.137 * np.array([0.936241 * np.cos(a), 0.936241 * np.sin(a), 0.351543])), unit=u.km
    )
    t = obs.tdb.jd
    eph = SPK.open(str(kernel))
    observer = (eph[0, 3].compute(t).T + eph[3, 399].compute(t).T) / AU + site.get_gcrs(
        obs
    ).cartesian.xyz.to(u.au).value.T
    jd = np.arange(2455230.0, 2455390.0, 10.0)
    planets = np.stack([eph[0, k].compute(jd).T / AU for k in [10, 1, 2, 3, 4, 5, 6, 7, 8]], axis=1)
    eph.close()
    return {
        "rd": np.array([[r["ra"], r["dec"]] for r in rows], float),
        "time": t,
        "station": observer,
        "night": np.floor(obs.mjd).astype(int),
        "year": np.array([x.year for x in obs.datetime]),
        "catalog": np.array([r["astcat"] for r in rows]),
        "jd": jd,
        "planets": planets,
    }


def rebuild(manifest, folder, kernel):
    """Use the recorded 0-based cutout centers. No positions are fixed in the PSF fits."""
    folder.mkdir(parents=True, exist_ok=True)
    tags = manifest["tags"]
    out = {k: manifest[k] for k in ("tags", "source_id", "crop")}
    fields = "ra,dec,ref_epoch,pmra,pmdec,parallax,phot_g_mean_mag,ruwe,ra_error,dec_error,pmra_error,pmdec_error,ra_pmra_corr,dec_pmdec_corr,ipd_frac_multi_peak,parallax_error,bp_rp"
    star_ids = ",".join(map(str, out["source_id"]))
    for k in (3, 4):
        q = f"SELECT source_id,{fields} FROM gaiadr{k}.gaia_source WHERE source_id IN ({star_ids})"
        stars = tap(q, f"hst-g{k}")
        out[f"dr{k}"] = (
            stars.set_index("source_id").loc[star_ids.split(","), fields.split(",")].to_numpy(float)
        )
    assert (
        hashlib.sha256(kernel.read_bytes()).hexdigest()
        == "c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2"
    )
    eph = SPK.open(str(kernel))
    out["dates"] = np.arange(2455390.0, 2456800.0, 10)
    out["planets"] = np.stack(
        [eph[0, k].compute(out["dates"]).T / AU for k in [10, 1, 2, 3, 4, 5, 6, 7, 8]], axis=1
    )
    filters, epochs, spt, frames = [], [], [], []
    texp = []
    for j, tag in enumerate(tags):

        def mast(suffix, tag=tag):
            name = f"{tag}_{suffix}.fits"
            return fetch(
                folder,
                name,
                "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HST/product/" + name,
            )

        ir = j >= 16
        hdr = fits.getheader(mast("spt"))
        spt.append([hdr["POSTNST" + k] for k in "XYZ"])
        with fits.open(mast("flt" if ir else "flc")) as f:
            h = f[0].header
            assert h["TARGNAME"] == "174567" and h["PROPOSID"] == 12237
            filters.append(h["FILTER"])
            start = Time(hdr["PSTRTIME"].replace(".", ":"), format="yday", scale="utc").tdb.jd
            beg, end = Time([h["EXPSTART"], h["EXPEND"]], format="mjd", scale="utc").tdb.jd
            epochs.append([start, beg, (beg + end) / 2, end])
            sub = out["crop"][out["crop"][:, 0] == j]
            x, y = sub[:, 2:].T
            w = WCS(f[1].header, f)
            ij = np.c_[x, y]
            delta = w.all_pix2world(ij, 0)
            jac = np.stack(
                [w.all_pix2world(ij + d, 0) - w.all_pix2world(ij - d, 0) for d in np.eye(2) / 2], axis=1
            )
            jac *= np.c_[np.cos(np.deg2rad(delta[:, 1])), np.ones(len(delta))][:, None, :] * 3.6e6
            local = np.c_[x + 1 - f[1].header["LTV1"], y + 1 - f[1].header["LTV2"]]
            assert ir or (f[1].header["CCDCHIP"] == 2 and local.max() < 682)
            frames.extend(np.c_[delta, jac.reshape(-1, 4), local])
            yy, xx = np.mgrid[-5:6, -5:6]
            idx = (y[:, None, None] + yy, x[:, None, None] + xx)
            if not ir:
                reads = np.stack([f[a].data[idx] for a in (1, 2, 3)], axis=1)
                out[f"u{j}"] = reads.astype("f4")
        if ir:
            with fits.open(mast("ima")) as f:
                assert f[0].header["SAMP_SEQ"] == "SPARS25" and f[0].header["NSAMP"] == 16
                # Reference pixels add a 5-pixel border in IMA. Zero read already subtracted.
                z = (idx[0] + 5, idx[1] + 5)
                texp.append([f["SCI", k].header["SAMPTIME"] for k in (1, 11, 6, 15)])
                out[f"i{j}"] = np.stack(
                    [np.stack([f[a, k].data[z] for a in ("SCI", "DQ")], axis=1) for k in (1, 11, 6, 15)]
                ).astype("f4")
    out["read_times"] = np.array(texp)
    out["frame"] = np.array(frames)
    out["filters"] = np.array(filters)
    for tag in set(filters):
        out[tag] = library(folder, tag)
    out["ep"] = np.array(epochs)
    out["hst"] = horizons(folder, out["ep"])
    out["spt"] = np.array(spt)
    t = out["ep"][:, 2]

    # Earth position, velocity and acceleration over the few minutes of an exposure.
    def earth(t):
        return eph[0, 3].compute(t).T + eph[3, 399].compute(t).T

    q = earth(t)
    a, b = earth(t + 0.01), earth(t - 0.01)
    out["earth"] = np.stack([q, (a - b) / 0.02, (a + b - 2 * q) / 0.0002], axis=1) / AU
    eph.close()
    out.update(optical_stamps(folder))
    out.update({"ps1_" + k: v for k, v in ground_inputs(kernel).items()})
    return out


def reference_coverage(folder, data):
    """Find omitted stars across the four subarrays, including high proper motions."""
    crop = data["crop"]
    centers = data["frame"][(crop[:, 1] == 0) & np.isin(crop[:, 0], [0, 8, 16, 20]), :2]
    region = " OR ".join(
        f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{a:.8f},{b:.8f},0.019))" for a, b in centers
    )
    q = f"SELECT source_id,ra,dec,pmra,pmdec,ref_epoch,parallax,phot_g_mean_mag,ruwe FROM gaiadr4.gaia_source WHERE {region}"
    stars = tap(q, "allstars")
    for j, tag in enumerate(data["tags"]):
        with fits.open(folder / (tag + ("_flc" if j < 16 else "_flt") + ".fits")) as f:
            sel = crop[:, 0] == j
            b = data["dr4"][crop[sel][1, 1] - 1]
            dt = (data["ep"][j, 2] - 2451545) / 365.25 + 2000 - 2017.5
            rd = (
                stars[["ra", "dec"]].values
                + (stars[["pmra", "pmdec"]].fillna(0).values - b[3:5]) * dt / 3.6e6
            )
            # Coarse registration within one pixel suffices for an 11-pixel stamp.
            delta = data["frame"][sel][1, :2] - b[:2]
            pix = WCS(f[1].header, f).all_world2pix(rd + delta, 0, quiet=True)
            other = ~stars.source_id.isin(map(str, data["source_id"]))
            inside = np.all((pix >= 4) & (pix <= 507), axis=1)
            assert not (other & inside & stars.pmra.notna()).any(), tag


def check():
    with np.load("hubble.npz") as f:
        ref = dict(f)
    out = rebuild(ref, C / "hst", C / "de440s.bsp")
    reference_coverage(C / "hst", out)
    assert ref.keys() == out.keys()
    for key, v in out.items():
        if v.dtype.kind == "f":
            np.testing.assert_allclose(
                v,
                ref[key],
                rtol=0,
                atol=1e-10 if key.startswith("ps1_") else 2e-6,
                equal_nan=True,
                err_msg=key,
            )
        else:
            np.testing.assert_array_equal(v, ref[key], err_msg=key)
    print(
        "HST frames, Gaia references, distortion, PSF library, spacecraft vectors and Pan-STARRS input match."
    )


if __name__ == "__main__":
    check()
