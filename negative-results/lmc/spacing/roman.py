"""Check the predicted interval in previously unused visits of the same eclipse pair."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import numpy as np
from profiles import HERE, P, E, save, wrap, pair, curve
from visits import select
from frames import frame, STORE
from field import register, aperture, xy
from validation import reference


def get_frames(fetch=False):
    planned = json.loads((HERE/"visits.json").read_text())
    jobs = [(v["index"],v["dataset"]) for v in planned]
    assert jobs==[(v["index"],v["dataset"]) for v in select()] and len(jobs)==136
    if fetch:
        with ThreadPoolExecutor(4) as pool:
            records = []
            for r in pool.map(frame,jobs):
                records.append(r)
                print(len(records),r["dataset"],flush=True)
        save("manifest.json",records)
    data = []
    records = json.loads((HERE/"manifest.json").read_text())
    assert jobs==[(r["index"],r["dataset"]) for r in records]
    for r in records:
        with np.load(STORE/(r["dataset"]+".npz")) as f:
            planes = [f[k] for k in ("data","dq","err")]
        for k,a in zip(("data","dq","err"),planes):
            if hashlib.sha256(a.tobytes()).hexdigest()!=r["sha256"][k]:
                raise IOError("Cutout digest mismatch")
        data.append((r,*planes))
    return data


def measure(batch):
    sky = reference()
    t = np.array([r["hjd"][0] for r,*_ in batch])
    p = wrap((t-E)/P)
    pred = np.array([r["phase"] for r in json.loads((HERE/"visits.json").read_text())])
    assert np.max(abs(wrap(p-pred)))<.001
    shift = register(batch,sky)
    result = dict(time=t.tolist(),phase=p.tolist(),shifts=shift.tolist(),apertures={})
    for radius in (1.5,2.1):
        f = np.array([aperture(d,q,xy(r,sky)+s,radius) for (r,d,q,e),s in zip(batch,shift)])
        present = np.isfinite(f).any(axis=0)
        scale = np.full(len(sky),np.nan)
        scale[present] = np.nanmedian(f[:,present],axis=0)
        comp = f[:,3:]/scale[3:]
        norm = np.nanmedian(comp,axis=1)
        adjusted = f/norm[:,None]
        outside = np.minimum(abs(p),.5-abs(p))>.095
        flux = adjusted[:,:2]/np.nanmedian(adjusted[outside,:2],axis=0)
        result["apertures"][str(radius)] = dict(
            flux=[[z if np.isfinite(z) else None for z in row] for row in flux],
            comparison_min=int(np.min(np.isfinite(comp).sum(axis=1))),
            normalization=norm.tolist())
    save("photometry.json",result)
    return result


def resample(data,rng,n=800):
    # Draw contiguous observed points within each eclipse in blocks of three.
    draws = []
    for _ in range(n):
        parts = []
        for j in (0,1):
            sub = data[abs(wrap(data[:,1]-.5*j))<.13]
            size = len(sub)
            ix = (rng.integers(0,size,size=(size+2)//3)[:,None]+np.arange(3))%size
            parts.append(sub[ix.ravel()[:size]])
        test = pair(np.concatenate(parts))
        if test:
            draws.append(test["D"])
    if len(draws)<.9*n:
        raise ValueError("Too many failed resamples")
    return dict(n=len(draws),sd=float(np.std(draws,ddof=1)),
                percentiles=np.percentile(draws,[2.5,50,97.5]).tolist())


def test(table):
    t,p = np.array(table["time"]),np.array(table["phase"])
    answer = {}
    for key,r in table["apertures"].items():
        f,b = np.asarray(r["flux"],float).T
        data = np.column_stack([t,p,f,np.full(len(p),.01)])
        data = data[np.isfinite(f)]
        points,depths,neighbors = [],[],[]
        for j,c in enumerate((-.002,.020)):
            x = wrap(p-.5*j)
            ok = np.isfinite(f)&(abs(x)<.13)
            points.append([int((ok&(x<c-.015)).sum()),int((ok&(x>c+.015)).sum())])
            near = abs(x-c)<.04
            edge = (abs(x)>.095)&(abs(x)<.13)
            depths.append(1-np.nanmedian(f[near])/np.nanmedian(f[edge]))
            neighbors.append(1-np.nanmedian(b[near])/np.nanmedian(b[edge]))
        out = dict(n=len(data),flanks=points,depths=depths,neighbor=neighbors,
                   main=pair(data),slope=pair(data,"slope"),gaussian=pair(data,"gaussian"))
        print(key,out,flush=True)
        answer[key] = out
    main,alt = answer["1.5"],answer["2.1"]
    f = np.asarray(table["apertures"]["1.5"]["flux"],float)[:,0]
    data = np.column_stack([t,p,f,np.full(len(p),.01)])[np.isfinite(f)]
    ci = resample(data,np.random.default_rng(3170602))
    main["resampling"] = ci
    center = main["main"]["D"]
    gates = dict(counts=bool(np.min(main["flanks"])>=10 and np.min(alt["flanks"])>=6),
                 controls=min(r["comparison_min"] for r in table["apertures"].values())>=15,
                 phase=bool(.015<center<.029 and ci["percentiles"][0]>.010),
                 centers=bool(np.max(abs(np.array(main["main"]["centers"])-[-.002,.020]))<.007),
                 variants=bool(all(z[k] is not None and abs(z[k]["D"]-center)<.004
                                   for z in (main,alt) for k in ("main","gaussian","slope"))),
                 signal=bool(min(main["depths"])>.12 and max(map(abs,main["neighbor"]))<.03))
    answer["checks"] = gates
    print("resampling",ci,"gates",gates)
    save("roman.json",answer)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--fetch",action="store_true")
    args = parser.parse_args()
    test(measure(get_frames(args.fetch)))
