"""Audit the fixed Roman phase windows against OGLE I photometry, without target images."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord

from places import CACHE,HERE,cohort,geometry,unit
from timing import shape
from optical import fetch

def median_interpolant(phase,mag,t):
    # First compress observations on the same night in the same phase cell.
    # This is a sensitivity check on the older harmonic fit, not independent evidence.
    index=np.floor((phase%1)*100).astype(int)%100
    groups={}
    for k,night,m in zip(index,np.floor(t),mag):
        groups.setdefault((k,night),[]).append(m)
    bins=[[] for _ in range(100)]
    for (k,_),vals in groups.items():
        bins[k].append(np.median(vals))
    mids=np.arange(.005,1.,.01)
    use=np.array([len(a)>=3 for a in bins])
    if use.sum()<50:
        return None
    values=np.array([np.median(a) for a in bins if len(a)>=3])
    return lambda x:np.interp(x,mids[use],values,period=1.)


def predicted(t,m,s,x,timing):
    fits={}
    for label,record in timing.items():
        if "template" in record:
            fits[label]=lambda a,b=record["template"]:shape(a,b)
    binned=median_interpolant(x,m,t)
    if binned is not None:
        fits["night_bin"]=binned
    return fits


def diagnostic(f,phase,on,off):
    grid=np.arange(1000)/1000
    quiet=np.quantile(f(grid),.10)
    rel=10**(-.4*(f(phase)-quiet))
    return (1-np.median(rel[on])/np.median(rel[off]),1-np.median(rel[off]),
            float(np.mean(rel[off]<.90)))


def build(download):
    _,_,_,jd,light,stamp=geometry()
    assert stamp==json.loads((HERE.parent/"coverage.json").read_text())["mast"]
    history=json.loads((HERE.parent/"timing.json").read_text())
    files={r["id"]:r for r in json.loads((HERE.parent/"optical.json").read_text())["targets"]}
    for row in cohort():
        name=row["ogle"]
        base=files[name]
        path=CACHE/"I"/(name+".dat")
        if download:
            fetch(path,base["I"])
        assert hashlib.sha256(path.read_bytes()).hexdigest()==base["sha256"]
        t,m,s=np.loadtxt(path).T
        keep=np.isfinite(t+m+s)&(s>0)&(s<.5)&(abs(m-float(row["I_max"]))<2.5)
        t,m,s=t[keep],m[keep],s[keep]
        epoch,period=float(row["epoch_hjd"]),float(row["period_days"])
        def phase(a):
            return ((a-epoch)/period+.5)%1-.5
        x=phase(t)
        fits=predicted(t,m,s,x,history[name])
        sky=SkyCoord(row["ra_hms"],row["dec_dms"],unit=("hourangle","deg"))
        point=unit(np.array([sky.ra.deg,sky.dec.deg]))
        y=phase(jd+light@point)
        for label,select in [("early",np.arange(len(y))<216),("late",np.arange(len(y))>=216)]:
            on=select&(abs(y)<.04)
            off=select&(abs(y)>.15)&(abs(y)<.35)
            assert on.sum()==int(row["near_primary_"+label]) and off.sum()==int(row["comparison_"+label])
            out=dict(target=name,role=row["role"],date=label,n_I=len(t),days=len(np.unique(np.floor(t))),
                     primary=int(on.sum()),baseline=int(off.sum()))
            for method in ["main","alternative","night_bin"]:
                metrics=diagnostic(fits[method],y,on,off) if method in fits else [None]*3
                for metric,v in zip(["contrast","baseline_loss","baseline_10pct_share"],metrics):
                    out[method+"_"+metric]="" if v is None else round(float(v),5)
            # Flag for scrutiny if either harmonic fit predicts appreciable
            # reference attenuation, or both models cannot be checked.
            if not {"main","alternative"}.issubset(fits):
                out["flag"]="optical_support_missing"
            elif any(out[f+"_baseline_loss"]>=.05 or out[f+"_baseline_10pct_share"]>=.10 for f in fits):
                out["flag"]="possible_reference_dimming"
            else:
                out["flag"]="no_reference_warning"
            yield out


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--fetch",action="store_true")
    p.add_argument("--check",action="store_true")
    args=p.parse_args()
    rows=list(build(args.fetch))
    output=io.StringIO()
    w=csv.DictWriter(output,fieldnames=list(rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    out=HERE/"optical_windows.csv"
    if args.check:
        assert out.read_text()==output.getvalue()
    else:
        out.write_text(output.getvalue(),encoding="utf-8",newline="\n")
    for r in rows:
        if r["role"]=="prospective":
            print(r["target"][-5:],r["date"],r["main_contrast"],r["night_bin_contrast"],r["flag"])
