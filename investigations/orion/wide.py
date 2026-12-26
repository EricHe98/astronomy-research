"""Check motions with zero assumed motion, with two detectors and two passbands."""
import json
import numpy as np
from images import HERE,load,save
from registration import BANDS,estimate,fit
from motion import field_state,projector,search
from controls import read,TARGETS
from score import DETS,directions


def register():
    BANDS["F146"] = "F162M"
    stars = json.loads((HERE/"stars.json").read_text())
    success = True
    for det in DETS:
        r,planes = load("F146",det)
        valid = [i for i,z in enumerate(stars) if fit(r,planes,z["F162M"]["center"]) is not None]
        if len(valid)<5:
            failed = dict(valid=valid,reference_count=len(stars),
                          flagged_fraction=float(((planes["dq"]&3)!=0).mean()),
                          reason="Insufficient registration sources")
            save(HERE/("wide_"+det+".json"),{"F146":failed})
            print(det,failed)
            success = False
            continue
        checks = estimate(r,planes,stars)
        success &= sum(z["use"] for z in checks["matches"])>=5 and checks["median"]<.035 and checks["delete_max"]<.025
        save(HERE/("wide_"+det+".json"),{"F146":checks})
    return success


def free_fit(band,det,sky,pred):
    state = field_state(band,det,sky,pred)
    p = projector(state,.60,.087,1)
    result = search(p,pred)
    return dict(vector=result["peaks"][0]["offset"],rho=result["peaks"][0]["correlation"],
                pixels=result["pixels"],stationary=result["stationary"])


def main():
    registered = register()
    records = json.loads((HERE/"result.json").read_text())["regions"][2:]
    outer = read("regions","WFI18")
    result = []
    for k,r in zip(TARGETS,records,strict=True):
        assert r["identifier"]==k
        sky = np.array(r["center"])
        observed = np.array(r["vector"])
        pred = np.array(outer[k-1]["expect"])
        fits = []
        for det in DETS:
            for band in ("F158","F146"):
                if not registered and band=="F146":
                    continue
                row = free_fit(band,det,sky,np.zeros(2))
                row.update(detector=det,band=band,change=np.linalg.norm(observed-row["vector"]))
                fits.append(row)
        alternative = [free_fit("F146",d,sky,pred) for d in DETS] if registered else []
        success = registered and all(z["pixels"]>=30 and z["rho"]>.70 and z["change"]<.09 for z in fits)
        result.append(dict(identifier=k,original=observed.tolist(),free=fits,predicted_window=alternative,
                           passed=success,summary=directions(sky,np.mean([z["vector"] for z in fits],axis=0))))
        print(k,success,"change",np.round([z["change"] for z in fits],3),
              "rho",np.round([z["rho"] for z in fits],3),
              "original window",np.round([np.linalg.norm(observed-z["vector"]) for z in alternative],3))
    n = sum(r["passed"] for r in result)
    save(HERE/"wide_results.json",dict(registered=registered,n=n,passed=n>=5,regions=result))


if __name__=="__main__":
    main()
