"""Flux-equivalent residuals from published profiles only, without opening any images."""
import argparse
import csv
import io
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.special import gammaincinv, chndtr

HERE=Path(__file__).resolve().parent
SEP=.495
KPC=2.46/SEP
# Model A, table 1 of Li et al. 2024. For each bulge: magnitude, R_e in kpc, n.
DATA={
    "F115W":("F115W",.031,.040,.062,21.28,(20.19,.44,2.37),(19.49,.41,2.47)),
    "F062":("F606W",.110,.058,.165,21.15,(22.10,.44,.75),(20.13,.35,2.10)),
    "F158":("F150W",.110,.128,.165,20.92,(19.24,.81,4.94),(19.23,.42,2.66)),
}


def flux(m):
    return 3631.e6*10**(-.4*m)


def bulge(profile,nodes):
    m,re,n=profile
    # In circular Sersic light, b_n (r/Re)^(1/n) is Gamma(2n,1) distributed.
    x,w=np.polynomial.legendre.leggauss(nodes)
    r=re/KPC*(gammaincinv(2*n,(x+1)/2)/gammaincinv(2*n,.5))**n
    theta=np.arange(nodes)*2*np.pi/nodes
    return (r[:,None]*np.cos(theta),r[:,None]*np.sin(theta),flux(m)*w[:,None]/(2*nodes))


def kernel(d2,sigma,aperture):
    # Circular Gaussian probability in an offset disk is the noncentral chi-square CDF.
    # Subtract the mean in 1.5-2 times the aperture, with the area ratio.
    def disk(k):
        return chndtr((aperture*k/sigma)**2,2,d2/sigma**2)
    return disk(1)-(disk(2)-disk(1.5))/(4-2.25)


def build(nodes):
    effects=[]
    scenarios=[]
    for band,(source,pixel,width,ap,mag,se,nw) in DATA.items():
        # Webb uses an empirical width. Add a square-pixel variance to the Roman design PSF.
        sigma=np.hypot(width/2.35482,0 if band=="F115W" else pixel/np.sqrt(12))
        hosts=[(SEP,bulge(se,nodes)),(0,bulge(nw,nodes))]
        for where,zoom in itertools.product(["NW","SE"],[.75,1.,1.25]):
            origin=0 if where=="NW" else SEP
            radius=ap*zoom
            response=kernel(0,sigma,radius)
            def estimate(scale=0,shift=0):
                sig=sigma*(1+scale)
                def value(d2):
                    return kernel(d2,sig,radius)/response
                centre=origin+shift*pixel
                comp=[float((w*value((x+loc-centre)**2+y**2)).sum()) for loc,(x,y,w) in hosts]
                return np.array([*comp,flux(mag)*value((SEP-centre)**2)])
            nominal=estimate()
            def record(mode,delta,result):
                effects.append(dict(band=band,proxy=source,location=where,aperture_arcsec=round(radius,6),
                    test=mode,perturbation=delta,SE_bulge_uJy=float(result[0]),
                    NW_bulge_uJy=float(result[1]),SE_point_uJy=float(result[2]),
                    total_uJy=float(result.sum()),response=float(response)))
            record("baseline",0,nominal)
            for size in (.001,.005,.01):
                record("relative_scale",size,nominal*size)
            for size in (-.05,-.03,-.01,.01,.03,.05):
                record("relative_width",size,estimate(scale=size)-nominal)
            for size in (-.10,-.03,.03,.10):
                record("shift_pixel",size,estimate(shift=size)-nominal)
            for fraction,change in itertools.product([.01,.05,.10,.20] if where=="NW" else [1.],[.05,.10,.20]):
                signal=flux(mag)*fraction*change
                scenarios.append(dict(band=band,location=where,aperture_arcsec=round(radius,6),
                    compact_fraction_of_SE=fraction,relative_change=change,signal_uJy=signal,
                    five_error_budget_uJy=signal/5,scale_budget_percent=100*signal/(5*abs(nominal.sum()))))
    return {"profile_effects":effects,"variability_grid":scenarios}


def csv_text(rows):
    f=io.StringIO()
    w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return f.getvalue()


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--check",action="store_true")
    p.add_argument("--convergence",action="store_true")
    args=p.parse_args()
    data=build(96)
    if args.convergence:
        finer=build(192)
        errors=[abs(r["total_uJy"]-f["total_uJy"]) for r,f in zip(data["profile_effects"],
                finer["profile_effects"],strict=True) if r["test"]!="baseline"]
        print("Maximum sensitivity shift under doubled quadrature",max(errors),"uJy")
    for filename,rows in data.items():
        path=HERE/(filename+".csv")
        if args.check:
            assert path.read_text()==csv_text(rows)
        else:
            path.write_text(csv_text(rows),encoding="utf-8",newline="\n")
    for b in DATA:
        for pos in ("NW","SE"):
            vv=[r for r in data["profile_effects"] if r["band"]==b and r["location"]==pos
                and r["aperture_arcsec"]==DATA[b][3]]
            print(b,pos,"nominal, scale +0.5%, width -1%/+1%, shift +/-0.03 pix",
               [round(vv[i]["total_uJy"],6) for i in (0,2,6,7,11,12)])
    print("Example changes")
    for v in data["variability_grid"]:
        if v["relative_change"]==.1 and v["compact_fraction_of_SE"] in [.05,1.] and v["aperture_arcsec"]==DATA[v["band"]][3]:
            print(v["band"],v["location"],v["signal_uJy"],v["scale_budget_percent"])
