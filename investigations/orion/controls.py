"""Test recovery on the true masks and compare displaced Webb patches."""
import sys
import json
import numpy as np
from images import HERE,save
from motion import setup,field_state,projector,search
from prior import CENTER

TARGETS = (2,3,7,9,10,13,16)


def read(base,det):
    return json.loads((HERE/f"{base}_{det}.json").read_text())


def nominal(det,key):
    if key in ("iron","molecular"):
        return next(q for q in read("motion",det)[key] if
                    q["radius"]==.60 and q["degree"]==2 and q["blur"]==.087)
    return read("regions",det)[key-1]["tests"][0]


def prepare(det,key):
    if key in ("iron","molecular"):
        state = setup(key,det)
        degree = 2
    else:
        row = read("regions","WFI18")[key-1]
        state = field_state("F158",det,np.array(row["center"]),np.array(row["expect"]))
        degree = 1
    return state,projector(state,.60,.087,degree)


def controls(key):
    state,proj = prepare("WFI16",key)
    expected = np.asarray(nominal("WFI18",key)["peaks"][0]["offset"])
    actual = float(proj["score"](expected))
    # Compare with a different piece of the very same Webb sky. Recompute
    # on a larger Webb stamp when necessary to include the full control patch.
    from images import native
    from motion import stamp
    from registration import BANDS
    w,planes = stamp(BANDS[state["band"]],"NIRCAM")
    c = state["sky"]
    x,y = np.rint(native(w,*c)).astype(int)
    larger = dict(state,sub=planes["data"][y-200:y+201,x-200:x+201].astype(float),
                  origin=state["origin"]+80)
    large = projector(larger,.60,.087,2 if isinstance(key,str) else 1)
    np.testing.assert_allclose(large["score"](expected),actual,atol=1.e-6)
    t = np.arange(16)*np.pi/8
    circle = np.column_stack([np.cos(t),np.sin(t)])
    shifts = np.concatenate([circle*1.8,circle*3.0])
    values = large["score"](expected-shifts)
    valid = values>=-1
    exceed = int(np.sum(values[valid]>=actual))
    return dict(correlation=actual,others=[float(v) if v>=-1 else None for v in values],
                valid=int(sum(valid)),at_least_as_high=exceed,passed=bool(sum(valid)>=20 and exceed<=1))


def synthetic(key,det,seed):
    state,p = prepare(det,key)
    best = nominal(det,key)
    displacement = np.array(best["peaks"][0]["offset"])
    model = best["amp"]*p["detrend"](p["forward"](displacement))
    residual = p["obs"]-model
    coords = state["rel"][p["mask"]]
    rng = np.random.default_rng(seed)
    dist = []
    trials = []
    for j in range(40):
        # Independent signs on 0.22 arcsecond square blocks. Add jitter to
        # the underlying displacement, with the same central template and mask.
        truth = displacement+rng.uniform(-.08,.08,size=2)
        for _ in range(100):
            if np.isfinite(p["forward"](truth)).all() and max(abs(truth))<.85:
                break
            truth = displacement+rng.uniform(-.08,.08,size=2)
        else:
            raise ValueError("Cannot plant an unmasked template")
        tile = np.floor(coords/.22+rng.random(2)).astype(int)
        _,idx = np.unique(tile,axis=0,return_inverse=True)
        obs = p["detrend"](best["amp"]*p["forward"](truth)+residual*rng.choice([-1,1],idx.max()+1)[idx])
        trial = dict(p,obs=obs,score=lambda x:p["score"](x,obs))
        ans = search(trial,state["pred"])
        offset = ans["peaks"][0]["offset"]
        error = np.linalg.norm(offset-truth)
        dist.append(error)
        trials.append([*truth,*offset])
    good = int(sum(np.array(dist)<.08))
    return dict(seed=seed,recovered=good,passed=good>=36,
                error_quantiles=np.percentile(dist,[50,90,95,100]).tolist(),planted_and_recovered=trials)


def main():
    result = {}
    for i,key in enumerate(("iron",*TARGETS)):
        obj = dict(controls=controls(key))
        for det in ("WFI18","WFI16"):
            record = read("regions",det)[key-1] if isinstance(key,int) else {}
            if "skip" in record:
                obj[det] = dict(passed=False,skip=record["skip"])
            else:
                obj[det] = synthetic(key,det,207000+10*i+(det=="WFI16"))
        result[str(key)] = obj
        print(key,obj["controls"]["valid"],obj["controls"]["at_least_as_high"],
              obj["WFI18"].get("recovered"),obj["WFI16"].get("recovered"),flush=True)
    save(HERE/"controls.json",result)


if __name__=="__main__":
    main()
