"""Uniform-disk brightness temperatures. No stellar atmosphere or energy-fit claim."""
from hashlib import sha256
from itertools import product
import json
import numpy as np
import pandas as pd
import requests
from scipy.optimize import brentq
from scipy.constants import h,k,c,parsec
from preflight import HERE,CACHE,save
from budget import ZERO

ROOT="https://wise2.ipac.caltech.edu/docs/release/prelim/expsup/figures/"
RSUN=6.957e8
GEOMETRY={"phoebe2":(.205,.164,70.1,2856),"legacy":(.203,.168,69.92,2829)}


def response(b):
    name="RSR-"+b.upper()+".txt"
    path=CACHE/name
    if not path.exists():
        r=requests.get(ROOT+name,timeout=90)
        r.raise_for_status()
        assert "per photon" in r.text[:160]
        path.write_bytes(r.content)
    wave,rsr,err=np.loadtxt(path).T
    # Constant F_nu calibration. Photons per d(lambda) scale as F_nu / lambda.
    w=rsr/wave
    freq=c*1e6/wave
    def planck(t):
        v=2*h*freq**3/(c*c*np.expm1(h*freq/(k*t)))
        return np.trapezoid(w*v,wave)/np.trapezoid(w,wave)
    return planck,dict(url=ROOT+name,sha256=sha256(path.read_bytes()).hexdigest())


def main():
    budget=json.loads((HERE/"budget.json").read_text())
    results={}
    cases=[]
    for band in ZERO:
        bb,provenance=response(band)
        b=budget[band]
        delta=b["flux"]["delta_mjy"]
        def disk(t,r,d):
            return 1.e29*np.pi*(r*RSUN/(d*parsec))**2*bb(t)
        for label,parallax,atten in product(GEOMETRY,[2.441,2.441-.0632,2.441+.0632],[0,.1]):
            primary,secondary,inc,night=GEOMETRY[label]
            distance=1000/parallax
            gain=np.sin(np.deg2rad(inc))*10**(-.4*atten)
            def diff(t):
                return gain*(disk(t,secondary,distance)-disk(night,secondary,distance))
            def invert(v):
                return brentq(lambda t:diff(t)-v,night,50000)
            lo,hi=b["mjy_working_range"]
            def heat(eff):
                return (night**4+.5*eff*29564**4*(primary/.891)**2)**.25
            cases.append(dict(band=band,geometry=label,parallax_mas=parallax,extinction_mag=atten,
                  primary_mjy=disk(29564,primary,distance)*10**(-.4*atten),day_k=invert(delta),
                  low_k=invert(lo),high_k=invert(hi),weak_mjy=diff(heat(.15)),strong_mjy=diff(heat(1))))
        t=pd.DataFrame([x for x in cases if x["band"]==band])
        results[band]=dict(**provenance,standard=t.iloc[0].to_dict(),envelope_k=[t.low_k.min(),t.high_k.max()],
            weak_mjy=[t.weak_mjy.min(),t.weak_mjy.max()],strong_mjy=[t.strong_mjy.min(),t.strong_mjy.max()],
            lambert_scattered_fraction=max((2/3)*(r/.891)**2*np.sin(np.deg2rad(inc))
                                             for _,r,inc,_ in GEOMETRY.values()))
    save(pd.DataFrame(cases),"disk_cases")
    (HERE/"disk.json").write_text(json.dumps(results,indent=2)+"\n")
    print(results)


if __name__=="__main__":
    main()
