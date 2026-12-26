"""Apply the written gates and retain the post-test DR25 comparison."""
import argparse
import json
import numpy as np
from footprints import OUT, TAP, save, table
from kepler_files import PAIRS, HALVES

QUERY = ("select kepid,kepoi_name,kepler_name,koi_period,koi_dicco_mra,koi_dicco_mra_err,"
         "koi_dicco_mdec,koi_dicco_mdec_err,koi_dikco_mra,koi_dikco_mra_err,koi_dikco_mdec,"
         "koi_dikco_mdec_err from q1_q17_dr25_koi where kepid in "
         "(6021275,6946199,12785320,5809890,11551692) order by kepid,kepoi_name")


def read(name):
    return json.loads((OUT/(name+".json")).read_text())


def evaluate(koi,rows,k,floor):
    pair = PAIRS[koi][k]
    good = True
    for d in rows:
        rolls = {r["q"]:r["season"] for r in d["quarters"]}
        for i in pair:
            r = d["signals"][str(i)]
            active = {rolls[int(q)] for q in r["events"]}
            good = good and len(active)>=2 and r["snr"]>=6 and r["n"]>=4
    c = [d["comparisons"][k] for d in rows]
    assert all(list(pair)==z["pair"] for z in c)
    sep = c[0]["separation"]
    x = np.array([z["along_cross"] for z in c])
    sd = np.array([z["scatter"] for z in c])
    e = np.hypot(sd,floor)
    weights = sd**-2
    avg = (weights*x).sum(0)/weights.sum(0)
    err = np.sqrt(1/weights.sum(0)+floor**2)
    fits = []
    for sign in [-1,0,1]:
        model = sep*sign
        consistent = np.all(np.abs(x-[model,0]) <= 2.5*e)
        alternatives = [0] if sign else [-sep,sep]
        excluded = all((np.all(np.abs(x[:,0]-alt)>=3*e[:,0]) and abs(avg[0]-alt)>=5*err[0])
                       for alt in alternatives)
        if good and consistent and excluded:
            fits.append(sign)
    return dict(koi=koi,pair=list(pair),coverage=good,sep=sep,combined=avg.tolist(),errors=err.tolist(),
                half_z=(x[:,0]/e[:,0]).tolist(),z_along=avg[0]/err[0],models=fits)


def evaluate_all():
    result = {}
    halves = [read("results_"+h) for h in HALVES]
    for floor in [.05,.1]:
        out = []
        for koi,pairs in PAIRS.items():
            for k in range(len(pairs)):
                a = evaluate(koi,[d[str(koi)] for d in halves],k,floor)
                out.append(a)
        result[str(floor)] = out
    return result


def check():
    a = read("sample")
    assert len(a["systems"])==323 and sum(len(z["frames"])>=2 for z in a["systems"])==195
    assert len(read("roman"))==17
    geo = read("geometry_check")
    assert len(geo)==5
    assert all(q["residual_arcsec"]<.054 for k,z in geo.items() if k!="284" for q in z["frames"])
    assert all(q["merged_angle_deg"]<7 for q in geo["284"]["frames"])
    for h,qs in HALVES.items():
        src = read("files_"+h)
        assert len(src["pixels"])=={"early":35,"late":40}[h] and all(z["q"] in qs for z in src["pixels"])
        for z in read("paired_"+h)["signals"].values():
            assert min(z["injected_correct"])>=63
            assert not z["observed"]["primary"]["excluded"]
    out = evaluate_all()
    expected = read("gates")
    assert out.keys() == expected.keys()
    for key, rows in out.items():
        for actual, saved in zip(rows, expected[key], strict=True):
            # The normalized offsets can differ by a few ulps across NumPy builds.
            assert len(actual["half_z"]) == len(saved["half_z"])
            assert np.all(np.isclose(actual["half_z"], saved["half_z"], rtol=0, atol=1e-12))
            assert {**actual, "half_z": saved["half_z"]} == saved
    for rows in out.values():
        assert [r["models"] for r in rows[:3]]==[[-1],[-1],[0]]
        assert not any(1 in r["models"] or -1 in r["models"] for r in rows[3:])
    for i,sign in [(1,-1),(2,1),(3,-1)]:
        d = read("empirical")["all"][str(i)]
        tests = [d["projected"],*d["odd_even"],*d["shifted"].values(),
                 *d["leave_roll"].values(),*d["leave_q"].values()]
        assert all(sign*z[0]>0 for z in tests)
    assert all(z["ratio"]<.09 for z in read("tess")["signals"].values())
    assert len(read("dr25_comparison")["rows"])==13
    print("Offline consistency checks passed")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check",action="store_true")
    if parser.parse_args().check:
        return check()
    rows,ref = table("centroids.csv",TAP,dict(query=QUERY,format="csv"))
    save(OUT/"dr25_comparison.json",dict(reference=ref,rows=rows))
    out = evaluate_all()
    for floor,results in out.items():
        for r in results:
            print(floor,r["koi"],r["pair"],np.round(r["combined"],3),np.round(r["errors"],3),
                  np.round(r["half_z"],2),round(r["z_along"],2),r["models"])
    save(OUT/"gates.json",out)


if __name__=="__main__":
    main()
