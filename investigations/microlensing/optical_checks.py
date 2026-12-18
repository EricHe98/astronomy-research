"""Local clump diagnostics, cross-instrument positions and a May persistence check."""
import json

from astropy.coordinates import SkyCoord
import astropy.units as u
import numpy as np
from scipy.ndimage import gaussian_filter

from acs_photometry import ACS, LEDGER, OUT, POS, fields, load, photometry, write
from guided_test import PREDICTIONS


def clump(data,k,radius):
    m = data["i_phot"][:,k]
    c = data["v_phot"][:,k]-m
    good = ((data["radius"]>2)&(data["radius"]<=radius)&data["match"]
            &(data["i_near"]>3)&(data["v_near"]>3))
    h,x,y = np.histogram2d(c[good],m[good],bins=(70,100),range=((-0.4,3.1),(15,25)))
    hs = gaussian_filter(h,(1.15,1.))
    ix,iy = np.unravel_index(np.argmax(hs[20:56,6:34]),hs[20:56,6:34].shape)
    return dict(color=float(x[ix+20]+.025),mag=float(y[iy+6]+.05),radius=radius,
                aperture=k-1,stars=int(good.sum()))


def growth(data):
    m = data["i_phot"][:,4]
    c = data["v_phot"][:,4]-m
    good = (data["radius"]>2)&(c>1)&(c<2)&(data["i_near"]>4)&(data["v_near"]>4)
    stats = []
    for start in (16.4,16.8,17.2,17.6,18.,18.4):
        sel = good&(m>start)&(m<=start+.4)
        stats.append(dict(start=start,n=int(sel.sum()),median_peak=float(np.median(data["i_phot"][sel,1])),
                          median_growth=float(np.median(data["i_phot"][sel,3]-m[sel]))))
    return stats


def compare(acs):
    rows = json.loads((OUT/"mask_registration.json").read_text())["guided"]
    matches = {}
    for key,forecast in PREDICTIONS.items():
        chosen = []
        for row in rows:
            if row["exclusions"]:
                continue
            peaks = [p["en_arcsec"] for p in row["peaks"]]
            if not peaks:
                continue
            distance = np.linalg.norm(np.array(peaks)-forecast,axis=1)
            if np.min(distance)<=.12:
                chosen.append(peaks[np.argmin(distance)])
        mid = np.median(chosen,axis=0)
        optical = np.array([r["en_arcsec"] for r in acs["within_1p5"]])
        diff = np.linalg.norm(optical-mid,axis=1)
        j = int(np.argmin(diff))
        matches[key] = dict(roman_median=mid.tolist(),count=len(chosen),
                            nearest_acs_index=j,distance_arcsec=float(diff[j]))
    return matches


def may_test(acs,matches):
    ledger = json.loads((OUT/"acs_may.json").read_text())[0]
    may = fields(ledger)
    d,w,wcs,start,zp = load(ledger)
    solution = may["summary"]["astrometry"]
    forecasts = {}
    for key in ("A","B","C"):
        r = acs["within_1p5"][matches[key]["nearest_acs_index"]]
        forecasts[key] = (r["en_arcsec"],r["v_phot"][4])
    forecasts["extra"] = ([-.390,-.486],18.90)
    tests = {}
    for key,(pos,mag) in forecasts.items():
        east,north = np.array(pos)+solution["offset_arcsec"]
        sky = SkyCoord(*POS,unit="deg").spherical_offsets_by(east*u.arcsec,north*u.arcsec)
        pix = np.array(wcs.world_to_pixel_values(sky.ra.deg,sky.dec.deg))-start
        if min(pix)<9 or np.any(pix>np.array(d.shape[::-1])-10):
            tests[key] = dict(covered=False,passes=False)
            continue
        forced = photometry(d,w,pix[None,:],zp)[0]
        distances = np.linalg.norm(may["en"]-pos,axis=1)
        j = int(np.argmin(distances))
        nearest = may["phot"][j,4]
        good = np.isfinite(forced[2]) and forced[2]>0
        tests[key] = dict(covered=bool(good),april_position=pos,april_mag=mag,
                          may_xy=(pix+start).tolist(),min_weight=float(forced[2]),
                          forced_mag=float(forced[4]) if np.isfinite(forced[4]) else None,
                          nearest_arcsec=float(distances[j]),
                          nearest_mag=float(nearest) if np.isfinite(nearest) else None,
                          passes=bool(good and distances[j]<=.10 and abs(nearest-mag)<=.40))
    valid = (solution["n"]>=10 and solution["median_loo_arcsec"]<.05 and tests["extra"]["covered"]
             and sum(tests[k]["passes"] for k in ("A","B","C"))>=2)
    return dict(summary=may["summary"],tests=tests,valid=bool(valid))


def main():
    acs = json.loads((OUT/"acs_measurements.json").read_text())
    with np.load(ACS/"apr_sources.npz",allow_pickle=False) as saved:
        data = {k:saved[k] for k in saved.files}
    modes = [clump(data,k,radius) for k in (3,4) for radius in (30,45,60)]
    diagnostic = []
    for j,r in enumerate(acs["within_1p5"]):
        if not r["v_match"] or min(r["i_nearest_pix"],r["v_nearest_pix"])<=3:
            continue
        values = []
        for mode in modes:
            k = mode["aperture"]+1
            if r["i_phot"][k] is None or r["v_phot"][k] is None:
                continue
            dm = r["i_phot"][k]-mode["mag"]
            dc = r["v_phot"][k]-r["i_phot"][k]-mode["color"]
            values.append(dict(dm=dm,dc=dc,in_window=bool(2.9<=dm<=4.2 and -.60<=dc<=.15)))
        diagnostic.append(dict(index=j,comparisons=values))
    matches = compare(acs)
    may = may_test(acs,matches)
    output = dict(matches=matches,clump_modes=modes,growth=growth(data),color_diagnostics=diagnostic,
                  clump_calibration_accepted=False,reason="Bright reference counts plateau and aperture growth changes",
                  may=may)
    write(OUT/"optical_checks.json",output)
    print("clump",[(round(m["color"],3),round(m["mag"],2)) for m in modes])
    print("matches",matches)
    print("bright reference",output["growth"])
    print("optical screening counts",[(s["index"],sum(v["in_window"] for v in s["comparisons"]))
                                       for s in diagnostic])
    print("May",may["valid"],may["tests"])


if __name__=="__main__":
    main()
