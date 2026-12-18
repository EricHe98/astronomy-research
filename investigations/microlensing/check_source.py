"""Recalculate the source-screen decisions from the small published evidence files."""
import json
from math import dist, isclose
from pathlib import Path
from statistics import median

OUT = Path(__file__).resolve().parent/"evidence"


def read(name):
    return json.loads((OUT/(name+".json")).read_text(encoding="utf-8"))


def require(ok,message):
    if not ok:
        raise ValueError(message)


def main():
    first = read("discovery_registration")["frames"]
    pilot = [i+1 for i,r in enumerate(first) if r["central_quality"] and r["median_other_peak"]>.75]
    require(len(first)==10 and pilot==[2,4,8,10],"Unexpected pilot selection")
    original = read("guided_result")
    require(len(original["frames"])==35 and all(r["exclusions"] for r in original["frames"]),
            "Primary calibration no longer fails as documented")
    revised = read("mask_registration")
    frames = revised["guided"]
    require([r["dataset"] for r in frames]==[r["dataset"] for r in original["frames"]],
            "Guided input mismatch")
    for row in frames:
        shifts = [t["en_delta"] for t in row["ties"]]
        center = [median(axis) for axis in zip(*shifts)]
        require(len(shifts)>=10 and dist(center,row["offset"])<1e-10,"Tie mismatch")
        errors = [dist(x,[median(axis) for axis in zip(*(shifts[:i]+shifts[i+1:]))])
                  for i,x in enumerate(shifts)]
        require(isclose(median(errors),row["median_loo_arcsec"],abs_tol=1e-10),"Offset error mismatch")
    april = read("acs_measurements")
    follow = read("optical_checks")
    for band in ("i","v"):
        a = april[band]["astrometry"]
        require(a["n"]>=10 and a["median_loo_arcsec"]<.05,"Poor Hubble calibration")
    for name,xy in original["predictions"].items():
        trial = revised["guided_summary"]["tests"][name]
        groups = [[],[]]
        for row in frames:
            require(not row["exclusions"],"Unexpected secondary exclusion")
            peaks = sorted((dist(xy,x["en_arcsec"]),x["en_arcsec"]) for x in row["peaks"])
            if peaks and peaks[0][0]<=.12:
                groups[int(row["index"]>18)].append(peaks[0][1])
        sizes = [len(g) for g in groups]
        require(sizes==trial["matched"],"Peak membership mismatch")
        halves = [[median(axis) for axis in zip(*g)] for g in groups]
        all_peaks = groups[0]+groups[1]
        passes = (sizes[0]>=.6*18 and sizes[1]>=.6*17 and dist(*halves)<.033 and
                  median(dist(x,xy) for x in all_peaks)<=.08)
        require(passes==trial["passes"] and passes==(name in "ABC"),"Repeatability mismatch")
        reference = [median(axis) for axis in zip(*all_peaks)]
        nearest = min(dist(reference,s["en_arcsec"]) for s in april["within_1p5"])
        require(isclose(nearest,follow["matches"][name]["distance_arcsec"],abs_tol=1e-9),
                "Hubble match mismatch")
        print(name,sizes,"April nearest",round(nearest*1000,1),"mas")
    may = follow["may"]
    require(may["valid"],"May observation is inconclusive")
    for name,test in may["tests"].items():
        passed = (test["min_weight"]>0 and test["nearest_arcsec"]<=.10 and
                  abs(test["nearest_mag"]-test["april_mag"])<=.40)
        require(passed==test["passes"] and passed==(name in ("A","B")),"May decision mismatch")
    eligible = []
    for r in follow["color_diagnostics"]:
        j = r["index"]
        star = april["within_1p5"][j]
        flags = []
        for m in follow["clump_modes"]:
            k = m["aperture"]+1
            dm = star["i_phot"][k]-m["mag"]
            dc = star["v_phot"][k]-star["i_phot"][k]-m["color"]
            flags.append(2.9<=dm<=4.2 and -.60<=dc<=.15)
        require(flags==[v["in_window"] for v in r["comparisons"]],"Color selection mismatch")
        if all(flags):
            eligible.append(j)
    require(eligible==[1,10] and not follow["clump_calibration_accepted"],"Source assessment changed")
    print("Two peaks pass all diagnostic windows. No unique source or host limit.")


if __name__=="__main__":
    main()
