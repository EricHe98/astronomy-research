"""Compare the width forecasts against independent, high-resolution spectra."""

from pathlib import Path
import numpy as np
from astropy.io import fits
from obtain import C, download
from split import FROZEN, line

URL = "https://mercatorvo.ster.kuleuven.be/getproduct/hermes/data/hermes/"
LIB = "https://set-p-stweb.bm.icts.kuleuven.be/spectra/"
OBS = {452186: "20130211", 584982: "20140903"}


def get(k):
    if k in OBS:
        name = f"{k:08d}_HRF_OBJ_ext_CosmicsRemoved_log_merged_cf.fits"
        url = URL + OBS[k] + "/reduced/" + name
    else:
        name = f"{k}_melchiors_spectrum.fits"
        url = LIB + name
    return download(C / name, url, {}, b"SIMPLE")


if __name__ == "__main__":
    import sys

    for k in map(int, sys.argv[1:]):
        with fits.open(get(k)) as z:
            h = z[0].header
            print(k, len(z), [(a.name, a.shape) for a in z][:6])
            print(
                {
                    x: h[x]
                    for x in h
                    if x
                    in (
                        "DATE-OBS",
                        "MJD-OBS",
                        "OBJECT",
                        "RA",
                        "DEC",
                        "BVCOR",
                        "CRVAL1",
                        "CDELT1",
                        "EXPTIME",
                        "BJD",
                        "HJD",
                        "CTYPE1",
                        "CRPIX1",
                        "VHELIO",
                        "OBSERVER",
                        "TELESCOP",
                    )
                    or "BARY" in x
                }
            )
