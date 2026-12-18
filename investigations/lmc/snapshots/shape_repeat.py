"""Test whether the post-October shape warning predicts large paired residuals."""
import json

import numpy as np
import pandas as pd

from census import HERE
from november import SEED,B
from october import score
from reserve import DATES


def stats(d):
    result={}
    for tag,u in [("flagged",d[d.flag]),("clear",d[~d.flag])]:
        result[tag]=dict(n=len(u),detectors=u.det18.nunique(),bad=int(u.bad.sum()),
                         extreme=int(u.extreme.sum()),warnings=int(u.warn.sum()))
        if len(u):
            result[tag]["risk"]=float(u.bad.mean())
            result[tag]["score"]=score(u)
    return result


def risk_difference(x):
    good=(x[:,0]>0)&(x[:,2]>0)
    return x[good,1]/x[good,0]-x[good,3]/x[good,2]


def compare(d,control_rms):
    v=stats(d)
    d=d.assign(fbad=d.flag&d.bad,clear=~d.flag,cbad=(~d.flag)&d.bad)
    totals=d.groupby("det18")[["flag","fbad","clear","cbad"]].sum()
    m=len(totals)
    draws=np.random.default_rng(SEED).multinomial(m,np.full(m,1/m),size=B)
    rd=risk_difference(draws@totals.to_numpy())
    deleted=risk_difference((np.ones((m,m))-np.eye(m))@totals.to_numpy())
    diff=risk_difference(totals.sum().to_numpy()[None,:])
    v["difference"]=float(diff[0]) if len(diff) else None
    v["ci"]=np.percentile(rd,[2.5,97.5]).tolist() if len(rd) else []
    v["missing_draws"]=B-len(rd)
    v["deletion_range"]=[float(min(deleted)),float(max(deleted))] if len(deleted) else []
    v["low_count"]=stats(d[d.nnew<=d.nnew.median()])
    v["high_count"]=stats(d[d.nnew>d.nnew.median()])
    v["median_count"]=float(d.nnew.median())
    v["outside"]=stats(d[~d.in_reduction])
    out=v["outside"]
    v["control_rms"]=control_rms
    v["checks"]=dict(size=min(v[k]["n"] for k in ["flagged","clear"])>=30,
                     blocks=min(v[k]["detectors"] for k in ["flagged","clear"])>=8,
                     lower=bool(len(rd) and v["ci"][0]>0),
                     deletion=bool(len(deleted)==m and min(deleted)>0),
                     outside=out["flagged"].get("risk",-1)>out["clear"].get("risk",2),
                     controls=control_rms<.30)
    v["passes"]=all(v["checks"].values())
    return v


def make():
    ledger=pd.read_csv(HERE/"reserve_ledger.csv")
    flags=pd.read_csv(HERE/"shape_reserve_ledger.csv")
    forms=pd.read_csv(HERE/"shape_ledger.csv").set_index("ogle")
    ref=json.loads((HERE/"reserve.json").read_text())
    result={}
    for day in DATES[1:]:
        p=ledger[(ledger.group=="primary")&(ledger.arm=="broad")&
                 (ledger.date==day)&(ledger.status=="usable")].copy().set_index("ogle")
        a=flags[flags.date==DATES[0]].set_index("ogle").loc[p.index]
        assert (a.n==p.n18).all()
        if day==DATES[1]:
            b=forms.loc[p.index,["extended_24","warnings_24","n_24"]].copy()
            b.columns=["extended","warnings","n"]
        else:
            b=flags[flags.date==day].set_index("ogle").loc[p.index]
        assert (b.n==p.nnew).all()
        p["flag"]=(a.extended+b.extended)>0
        p["warn"]=(a.warnings+b.warnings)>0
        residual=abs(p.delta-p.offset-p.prediction)
        p["bad"]=residual>.30
        p["extreme"]=residual>1
        v=compare(p,ref[day]["broad"]["controls"]["rms"])
        result[day]=v
    result["both"]=all(result[k]["passes"] for k in DATES[2:])
    return result


if __name__=="__main__":
    v=make()
    for date in DATES[1:]:
        t=v[date]
        print(date,[(t[k]["bad"],t[k]["n"]) for k in ("flagged","clear")],
              "difference interval",t["ci"],"failed",[k for k,val in t["checks"].items() if not val])
    (HERE/"shape_repeat.json").write_text(json.dumps(v,indent=2,allow_nan=False)+"\n")
