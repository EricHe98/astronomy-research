"""Offline consistency checks of the Orion report using small tables only."""
from pathlib import Path
import json
import numpy as np

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE/(name+".json")).read_text())


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    coverage = read("inventory")
    assert coverage["selected_records"]==2160 and len(coverage["roman"])==10
    expected = {r["dataset"] for r in coverage["roman"] if r["filter"] in ("F146","F158","F213")}
    frames = read("wfi16")+read("wfi18")+read("wide")
    assert len(frames)==6 and {r["dataset"] for r in frames}==expected
    for r in frames+read("webb"):
        assert r["max_error_pixels"]<.005
        assert all(len(z)==64 for z in r["sha256"].values())
    result = read("result")
    assert all(result["registration"].values())
    first,second,*group = result["regions"]
    assert first["identifier"]=="iron" and second["identifier"]=="molecular"
    assert not first["passed"] and not second["passed"]
    assert first["detectors"][1]["mincorr"]<.75 and second["gap"]>.7
    original = read("regions_WFI18")
    repeated = read("regions_WFI16")
    stars = [s["F162M"]["center"] for s in read("stars")]
    assert len(original)==len(repeated)==17
    sample = [r["number"] for r in original if r.get("consistent") and
              np.min(np.linalg.norm(np.subtract(stars,r["center"]),axis=1))>.1]
    assert sample==[2,3,7,9,10,13,16]
    controls = read("controls")
    stationary = read("stationary")
    wide = read("wide_results")
    assert not wide["registered"] and not wide["passed"] and wide["n"]==0
    for det in ("WFI18","WFI16"):
        assert read("wide_"+det)["F146"]["valid"]==[]
    assert sum(q[d]["recovered"] for q in controls.values() for d in ("WFI18","WFI16"))==638
    assert all(z["mimic"]==0 and z["within_zero"]==40 for r in stationary.values() for z in r.values())
    origin = np.array(read("prior")["origin"])
    stable = []
    angles = []
    for k,r,t in zip(sample,group,wide["regions"],strict=True):
        assert r["identifier"]==t["identifier"]==k and r["passed"]
        a,b = original[k-1],repeated[k-1]
        assert a["consistent"] and b["consistent"]
        v = np.mean([a["offset"],b["offset"]],axis=0)
        np.testing.assert_allclose(v,r["vector"])
        assert np.linalg.norm(np.subtract(a["offset"],b["offset"]))<.07
        u = np.asarray(a["center"])-origin
        np.testing.assert_allclose(u@v/np.linalg.norm(u),r["radial"])
        assert r["radial"]>0
        unit = v/np.linalg.norm(v)
        test = [u,u+[60,0],u-[60,0]]
        angles.append([np.degrees(np.arccos((unit@z)/np.linalg.norm(z))) for z in test])
        trial = np.array([q["vector"] for q in t["free"]])
        if np.max(np.linalg.norm(trial-v,axis=1))<.09 and all(z["rho"]>.70 and z["pixels"]>=30 for z in t["free"]):
            stable.append(k)
        else:
            assert k==2 and u@trial.mean(axis=0)<0
        q = controls[str(k)]
        assert q["controls"]["valid"]>=20 and q["controls"]["at_least_as_high"]<=1
        for det in ("WFI18","WFI16"):
            trials = np.array(q[det]["planted_and_recovered"])
            assert np.sum(np.linalg.norm(trials[:,:2]-trials[:,2:],axis=1)<.08)>=36
    med = np.median(angles,axis=0)
    np.testing.assert_allclose(med,result["group"]["median_angles"])
    assert result["group"]["passed"] and min(med[1:])>med[0]+10
    assert stable==[3,7,9,10,13,16]
    print("Seven regions replicate on two detectors. Six retain their F158 shift under recentering.")
    print("Failed tests retained for HH 207, the molecular knot and the F146 check.")


if __name__=="__main__":
    main()
