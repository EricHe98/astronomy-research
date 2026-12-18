"""Do the literature-centered windows manufacture outward motion?"""
import numpy as np
from controls import TARGETS,nominal,prepare
from score import DETS
from motion import search
from inventory import HERE,save


def test(key,det):
    rng = np.random.default_rng(90210+key+100*(det=="WFI16"))
    state,p = prepare(det,key)
    base = nominal(det,key)
    v = np.array(base["peaks"][0]["offset"])
    residual = p["obs"]-base["amp"]*p["detrend"](p["forward"](v))
    coords = state["rel"][p["mask"]]
    fitted = []
    for _ in range(40):
        tile = np.floor(coords/.22+rng.random(2)).astype(int)
        _,idx = np.unique(tile,axis=0,return_inverse=True)
        mock = p["detrend"](base["amp"]*p["forward"](np.zeros(2))+
                            residual*rng.choice([-1,1],idx.max()+1)[idx])
        trial = dict(p,obs=mock,score=lambda x:p["score"](x,mock))
        fitted.append(search(trial,state["pred"])["peaks"][0]["offset"])
    dist = np.linalg.norm(fitted,axis=1)
    return dict(n=len(fitted),within_zero=int(np.sum(dist<.08)),
                mimic=int(np.sum(np.linalg.norm(np.asarray(fitted)-v,axis=1)<.08)),
                largest=np.max(dist),q95=np.percentile(dist,95))


if __name__=="__main__":
    results = {}
    for key in TARGETS:
        results[str(key)] = {det:test(key,det) for det in DETS}
        print(key,[(r["within_zero"],r["mimic"],round(r["largest"],3))
                   for r in results[str(key)].values()],flush=True)
    save(HERE/"stationary.json",results)
