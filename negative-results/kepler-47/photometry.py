"""Archive photometry and independent RVS check."""

import numpy as np
from obtain import C, stars, get
from concurrent.futures import ThreadPoolExecutor

KIC = 10020423
SECTORS = [14, 15, 40, 41, 54, 55, 74, 75, 81, 82]
KEPLER = "2009131105131 2009166043257 2009259160929 2009350155506 2010078095331 2010174085026 2010265121752 2010355172524 2011073133259 2011177032512 2011271113734 2012004120508 2012088054726 2012179063303 2012277125453 2013011073258 2013098041711 2013131215648".split()
SPOC = {
    14: "2019198215352-0150",
    15: "2019226182529-0151",
    40: "2021175071901-0211",
    41: "2021204101404-0212",
    54: "2022190063128-0227",
    55: "2022217014003-0242",
    74: "2024003055635-0269",
    75: "2024030031500-0270",
    81: "2024196212429-0276",
    82: "2024223182411-0278",
}


def light(s):
    from astropy.io import fits

    if s > 100:
        start, proc = SPOC[s - 100].split("-")
        key = f"mast:TESS/product/tess{start}-s{s-100:04d}-0000000271548206-{proc}-s_lc.fits"
    elif s < 0:
        key = f"mast:Kepler/url/missions/kepler/lightcurves/0100/010020423/kplr010020423-{KEPLER[-s-1]}_llc.fits"
    else:
        raise ValueError(s)
    p = get("https://mast.stsci.edu/api/v0.1/Download/file/?uri=" + key)
    with fits.open(p) as h:
        a = h[0].header
        b = h[1].header
        assert b["TIMESYS"].strip().upper() == "TDB"
        assert int(a["KEPLERID" if s < 0 else "TICID"]) == (KIC if s < 0 else 271548206)
        print(
            s,
            len(h[1].data),
            b["BJDREFI"],
            b.get("TIMEDEL"),
            b.get("CROWDSAP"),
            flush=True,
        )
        return p


def download():
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(light, [-j for j in range(2, 19)] + [100 + j for j in SECTORS]))


if __name__ == "__main__":
    download()
