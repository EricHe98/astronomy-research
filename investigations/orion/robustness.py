"""Compare detector offsets, stellar ties and the original and zero-shift fit windows."""
import json
import numpy as np
from controls import TARGETS,read
from inventory import HERE,save
from score import DETS,directions


def registration(det):
    z = read("registration",det)["F158"]
    refs = [v for v in z["matches"] if v["use"]]
    positions = np.array([k["F162M"]["center"] for k in json.loads((HERE/"stars.json").read_text())])
    p = positions[[v["index"] for v in refs]]
    d = np.array([v["delta"] for v in refs])
    # References 4 and 12 overlap published iron-feature neighborhoods.
    # Test exclusion and a position-dependent correction.
    valid = np.array([v["index"] not in (4,12) for v in refs])
    design = np.column_stack([np.ones(len(p)),p])
    affine = np.linalg.lstsq(design[valid],d[valid],rcond=None)[0]
    base = np.asarray(z["shift"])
    return np.median(d[valid],axis=0)-base,affine,base


def main():
    main = json.loads((HERE/"result.json").read_text())["regions"][2:]
    control = json.loads((HERE/"wide_results.json").read_text())["regions"]
    ties = [registration(det) for det in DETS]
    velocities,rows = [],[]
    for a,b,k in zip(main,control,TARGETS,strict=True):
        assert a["identifier"]==b["identifier"]==k
        v = np.asarray([z["vector"] for z in a["detectors"]])
        offsets = np.array([np.r_[1.,a["center"]]@c-z for _,c,z in ties])
        w = np.asarray([z["vector"] for z in b["free"]])
        assert all(z["band"]=="F158" for z in b["free"])
        variations = np.array([v.mean(0),w.mean(0),
                               (v-np.asarray([z[0] for z in ties])).mean(0),(v-offsets).mean(0)])
        summary = [directions(a["center"],q) for q in variations]
        stable = all(z["pixels"]>=30 and z["rho"]>.70 and z["change"]<.09 for z in b["free"])
        rows.append(dict(number=k,window_stable=stable,drift=(v[1]-v[0]).tolist(),
                         omit_candidates=[z[0].tolist() for z in ties],affine_shifts=offsets.tolist(),
                         variants=summary))
        velocities.append(v[1]-v[0])
    common = np.median(velocities,axis=0)
    print("Median WFI16 minus WFI18",common)
    for r in rows:
        print(r["number"],r["window_stable"],
              np.round([z["rate_mas_year"] for z in r["variants"]],1),
              np.round([z["angles"][0] for z in r["variants"]],1))
    save(HERE/"robustness.json",dict(median_detector_shift=common.tolist(),regions=rows))


if __name__=="__main__":
    main()
