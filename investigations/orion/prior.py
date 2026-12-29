"""Propagate the published angular motions. No image fitting."""
import numpy as np
from astropy.time import Time
from inventory import DEC, HERE, save

# Bally et al. A&A 579 A130 (2015), Tables 1 and 2. Published quantities
# are seconds of RA after 05:35, arcseconds south after -05:20,
# total angular displacement (arcsec) and position angle east of north.
PAIR = {"molecular":[12.625,55.22,.88,346.],"iron":[12.521,50.12,.68,345.]}
SPAN = (56290-54165)/365.25
DEG = np.pi/180.
CENTER = np.array([(14.35-12.58)*15*np.cos(DEC*DEG),52.6-148.5])


def prior(key):
    ra,dec,displacement,angle = PAIR[key]
    point = np.array([(ra-12.58)*15*np.cos(DEC*DEG),52.6-dec])
    rate = displacement/SPAN*np.array([np.sin(angle*DEG),np.cos(angle*DEG)])
    d_early = (Time("2022-10-01T09:00:00").mjd-56290)/365.25
    d_late = (Time("2026-10-08T12:00:00").mjd-56290)/365.25
    # Treat Table 2 positions as an approximate indication of the 2013
    # locations. Published coordinates have no independently checked frame
    # tie here. The difference vector is insensitive to the position epoch.
    return dict(published_offset=point.tolist(),per_year=rate.tolist(),
                approx_2022=(point+d_early*rate).tolist(),approx_2026=(point+d_late*rate).tolist(),
                expected_motion=((d_late-d_early)*rate).tolist())


if __name__=="__main__":
    out = {name:prior(name) for name in PAIR}
    for year in ("2022","2026"):
        out["separation_"+year] = np.linalg.norm(np.subtract(out["molecular"]["approx_"+year],
                                                             out["iron"]["approx_"+year]))
    out["closing"] = out["separation_2022"]-out["separation_2026"]
    out["origin"] = CENTER.tolist()
    print(out)
    save(HERE/"prior.json",out)
