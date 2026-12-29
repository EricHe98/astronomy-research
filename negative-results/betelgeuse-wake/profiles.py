"""Common velocity windows for the seven Dupree et al. (2026) transitions."""

import sys

import numpy as np
import pandas as pd
from astropy.io import fits

from obtain import C, load

LIGHT = 299792.458
AIR = np.array([2692.834, 2852.127, 2516.112, 2585.876, 2724.883, 2727.538, 2730.734])
s = (1e4 / AIR) ** 2
VAC = AIR * (1 + 1e-8 * (8342.13 + 2406030 / (130 - s) + 15997 / (38.9 - s)))
VSYS = {"hst": 20.7, "older": 20.7, "tau": 54.3, "gcru": 21.0, "ori": 20.7}
TERMS = ["Fe2693", "Mg2852", "Si2516", "Fe2586", "Fe2725", "Fe2728", "Fe2731"]
NPIX = 56


def read_one(row, key):
    n = row.obs_id
    is_stis = key in ("hst", "older")
    with fits.open(load(n)) as f:
        h = f[0].header
        t = f[1].data
        if is_stis:
            hd = f[1].header
            assert h["TARGNAME"] in ["HD39801", "-ALF-ORI"] and h["CENWAVE"] == 2707
            assert h["OPT_ELEM"] == "E230M" and abs(hd["EXPSTART"] - row.t_min) < 0.001
            prop = (
                h["APERTURE"],
                h["POSTARG1"],
                hd["PA_APER"],
                h["QUALITY"],
                hd["EXPTIME"],
            )
            assert h["POSTARG2"] == 0.0
        else:
            aper = row.Aper
            assert (
                h["CAMERA"].lower() == n[:3]
                and h["IMAGE"] == int(n[3:])
                and h["DISPERSN"] == "HIGH"
            )
            assert (
                h["APERTURE"] == aper
                and abs(h[aper[0] + "JD-OBS"] - 2400000.5 - row.t_min) < 0.001
            )
            prop = (aper, np.nan, np.nan, "", h[aper[0] + "EXPTIME"])
        # Select the echelle order with the nearest centre, independent of the flux.
        if is_stis:
            centers = t["WAVELENGTH"].mean(axis=1)
        else:
            centers = t["WAVELENGTH"] + (t["NPOINTS"] - 1) * t["DELTAW"] / 2.0
        lines = np.full((len(VAC), 4, NPIX), np.nan, dtype="<f4")
        for i, line in enumerate(VAC):
            q = t[np.argmin(abs(centers - line))]
            if is_stis:
                w = q["WAVELENGTH"]
                flux = q["FLUX"].astype(float)
                err = q["ERROR"].astype(float)
                dq = q["DQ"] & hd["SDQFLAGS"]
            else:
                # MXHI arrays are padded on both sides. STARTPIX is one-based.
                pix = np.arange(768) + 1 - int(q["STARTPIX"])
                w = q["WAVELENGTH"] + pix * q["DELTAW"]
                flux = q["ABS_CAL"].astype(float)
                factor = np.divide(
                    flux, q["NET"], out=np.zeros_like(flux), where=q["NET"] != 0
                )
                err = abs(factor) * q["NOISE"]
                dq = q["QUALITY"].astype(int).copy()
                dq[(pix < 0) | (pix >= q["NPOINTS"])] = -2
            vel = (w / line - 1) * LIGHT - VSYS[key]
            j = abs(vel) < 118.0
            assert j.sum() <= NPIX
            lines[i, :, : j.sum()] = np.array(
                [vel[j], flux[j] * 1e12, err[j] * 1e12, dq[j]]
            )
    record = [key, n, row.t_min, *prop, row.raw_sha256]
    return record, lines


def build(keys, base):
    rows, arr = [], []
    for key in keys:
        d = pd.read_csv(C / f"objects-{key}.csv")
        for row in d.itertuples(index=False):
            info, lines = read_one(row, key)
            rows.append(info)
            arr.append(lines)
    df = pd.DataFrame(
        rows,
        columns=[
            "sample",
            "id",
            "mjd",
            "aperture",
            "offset",
            "pa",
            "comment",
            "exposure",
            "file_sha256",
        ],
    )
    assert df.id.is_unique
    df.to_csv(str(base) + ".csv", index=False, float_format="%.12g")
    np.savez_compressed(str(base) + ".npz", spec=np.stack(arr))


def read(base="spectra"):
    meta = pd.read_csv(
        str(base) + ".csv",
        keep_default_na=False,
        na_values={"offset": [""], "pa": [""]},
    )
    with np.load(str(base) + ".npz") as f:
        spec = f["spec"].astype(float)
    assert spec.shape == (len(meta), len(VAC), 4, NPIX)
    return meta, spec


if __name__ == "__main__":
    if "--calibrate" in sys.argv:
        build(["hst", "tau", "gcru"], C / "cal")
    else:
        build(["hst", "tau", "gcru", "older", "ori"], "spectra")
