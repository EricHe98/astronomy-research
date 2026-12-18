"""Apply the two-detector criteria of VALIDATION.md before follow-up tests."""
import json
import numpy as np
from controls import read,nominal,TARGETS
from motion import POINTS
from prior import CENTER,prior
from inventory import HERE,save

DETS = ("WFI18","WFI16")
YEARS = 4.02


def directions(c,v):
    r = np.asarray(c)-CENTER
    mag = np.linalg.norm(v)
    def angle(offset):
        u = r-[offset,0]
        return np.degrees(np.arccos(np.clip((u@v)/(np.linalg.norm(u)*mag),-1,1)))
    radial = float(v@r/np.linalg.norm(r))
    return dict(vector=v.tolist(),rate_mas_year=1000*mag/YEARS,radial=radial,
                timescale_years=np.linalg.norm(r)*YEARS/radial if radial>0 else None,
                angles=[angle(0),angle(-60),angle(60)])


def primary(det,key):
    sets = read("motion",det)[key]
    fit = nominal(det,key)
    best = fit["peaks"][0]
    v = np.asarray(best["offset"])
    closest = max([q["correlation"] for q in fit["peaks"][1:] if np.linalg.norm(v-q["offset"])>.15]+[-1])
    spread = max(np.linalg.norm(v-q["peaks"][0]["offset"]) for q in sets)
    mincorr = min(q["peaks"][0]["correlation"] for q in sets)
    footprint = min(q["pixels"] for q in sets)
    error = np.linalg.norm(v-prior(key)["expected_motion"])
    theta = directions(POINTS[key],v)["angles"][0]
    gates = dict(baseline=best["correlation"]>.85,unique=best["correlation"]-closest>.15,
                 consistency=bool(spread<.075),correlation=mincorr>.75,count=footprint>=30,
                 literature=bool(error<.10),angle=bool(theta<15))
    return dict(vector=v.tolist(),spread=spread,mincorr=mincorr,pixels=footprint,error=error,
                angle=theta,checks=gates,passed=all(gates.values()))


def main():
    qa = json.loads((HERE/"controls.json").read_text())
    out = dict(registration={},regions=[])
    for det in DETS:
        for band,z in read("registration",det).items():
            ok = sum(r["use"] for r in z["matches"])>=5 and z["median"]<.035 and z["delete_max"]<.025
            out["registration"][det+"_"+band] = ok
    registered = all(out["registration"].values())
    for key in ("iron","molecular",*TARGETS):
        if isinstance(key,str):
            records = [primary(d,key) for d in DETS]
            vectors = np.array([r["vector"] for r in records])
            ok = all(r["passed"] for r in records)
            center = POINTS[key]
            local = dict(detectors=records)
            limit = .06
        else:
            records = [read("regions",d)[key-1] for d in DETS]
            assert all(z["number"]==key for z in records)
            vectors = np.array([r["offset"] for r in records])
            ok = all(r["consistent"] for r in records) and min(np.linalg.norm(vectors,axis=1))>.12
            center = records[0]["center"]
            local = dict(detectors=[dict(vector=r["offset"],spread=r["scatter"],
                                        correlation=r["tests"][0]["peaks"][0]["correlation"],
                                        passed=r["consistent"]) for r in records])
            limit = .07
        gap = np.linalg.norm(vectors[1]-vectors[0])
        tests = qa.get(str(key),{})
        recovery = all(tests.get(which,{}).get("passed",False) for which in (*DETS,"controls"))
        passed = bool(registered and ok and gap<limit and recovery)
        local.update(identifier=key,center=center,gap=gap,passed=passed,controls=recovery)
        if passed:
            local.update(directions(center,vectors.mean(axis=0)))
        out["regions"].append(local)
        print(key,passed,"detector gap",round(gap,4))
    valid = [r for r in out["regions"][2:] if r["passed"]]
    angles = np.median([r["angles"] for r in valid],axis=0)
    radial = all(r["radial"]>0 for r in valid)
    out["group"] = dict(n=len(valid),median_angles=angles.tolist(),all_outward=radial,
                        passed=bool(len(valid)>=5 and radial and angles[0]<20 and min(angles[1:])>angles[0]+10))
    print(out["group"])
    save(HERE/"result.json",out)


if __name__=="__main__":
    main()
