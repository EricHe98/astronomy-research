"""Recalculate key estimates and decision gates from compact tables without network access."""
import argparse
import json
from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from census import HERE
from november import ARC, design, mag, phase, summary
from october import score, uncertainty
from october_match import locate


def read(name):
    return json.loads((HERE/(name+".json")).read_text())


def records(name):
    return pd.read_csv(HERE/(name+".csv"))


def compare(source,saved):
    for k,v in source.items():
        np.testing.assert_allclose(v,saved[k],rtol=2e-6,atol=2e-8,err_msg=k)


def tests():
    # Epoch convention independent of the folding code. JD 2456000.25 = MJD 55999.75.
    r=SimpleNamespace(ra=0.,dec=0.,maximum=6000.25,period=.53)
    t=np.array([55999.75,55999.75+.53/4])
    np.testing.assert_allclose(phase(r,t,np.zeros((2,3))),[0,.25],atol=1e-9)
    dt=np.tile([.001,0.,0.],(2,1))
    np.testing.assert_allclose(phase(r,t,dt),[.001/.53,.25+.001/.53],atol=1e-9)
    b=np.array(read("november")["RRab"]["full"])
    X=design(np.arange(1000)/1000,.55)
    assert abs((1+X@b).mean()-1)<1e-12
    assert mag(1.2)<0<mag(.8)
    pts=np.array([[0,0,0],[1,0,0],[1,.15,0],[2,0,0],[3,0,0]],float)/ARC
    data=(pts,cKDTree(pts),None,None,None)
    data=(*data[:2],np.ones(5),np.ones(5),np.array([1,1,1,0,1],bool))
    inp=np.array([[0,.08,0],[1,0,0],[2,0,0],[3,0,0],[3,.01,0]],float)/ARC
    assert locate(inp,data)[2].tolist()==[True,False,False,False,False]
    assert locate(inp,data,.06)[2].tolist()==[False,True,False,False,False]


def counts(name):
    d=records(name+"_counts")
    assert (d.near==d.multiple+d.shared+d.bad+d.used).all()
    files=read(name+"_catalogues")
    assert len(files)==len({r["name"] for r in files})
    assert {v["name"] for v in files}<=set(d.name)
    assert all(len(v["sha256"])==64 for v in files)
    print(name,len(files),"files,",sum(v["rows"] for v in files),"input rows")


def check(include_reserve=True):
    tests()
    x=records("optical_parent")
    a=records("november_ledger")
    b=records("november_test")
    z=records("october_ledger")
    assert x.ogle.is_unique and len(x)==933
    assert x.ogle.equals(a.ogle) and x.ogle.equals(z.ogle)
    assert ((x.n_early>0)&(x.n_late>0)).sum()==509
    assert len(b)==288 and set(b.ogle)==set(a.ogle[a.reason=="usable"])
    assert (a.raw.fillna(0)==a[["early","late","bad"]].sum(axis=1)).all()
    assert a.loc[a.reason=="usable","source_id"].is_unique
    v=read("november")
    for label,d in b.groupby("group"):
        compare(summary(d),v[label])
    q=v["primary"]
    boot=v["RRab"]["bootstrap"]
    compare({k:q[k] for k in ["raw","corrected","tail0","tail1","gain"]},
            dict(zip(boot["order"],boot["fit"])))
    nov=dict(count=q["stars"]>=60,detectors=q["detectors"]>=8,gain=q["gain"]>=.2,
        lower=boot["ci"][0][-1]>0,bias=abs(q["bias1"])<.02,
        split=q["first1"]<q["first0"] and q["last1"]<q["last0"],
        shifted=q["shifted"]>q["corrected"],deletion=min(w[-1] for w in boot["delete"].values())>0)
    assert all(nov.values())
    counts("october")
    u=read("october")
    for label,d in z[z.status=="usable"].groupby("group"):
        compare(score(d),u[label])
    p=z[(z.status=="usable")&(z.group=="primary")]
    np.testing.assert_allclose(uncertainty(p,"det18")["ci"],u["det18"]["ci"],atol=1e-8)
    o=u["primary"]
    oct_tests=dict(count=o["n"]>=50,detectors=o["detectors"]>=8,gain=o["gain"]>=.15,
        lower=u["det18"]["ci"][0][-1]>0,unadjusted=u["unadjusted"]["gain"]>0,
        outside=u["outside_reduction"]["gain"]>0,controls=u["controls"]["rms"]<o["predicted"],
        deletion=min(w[-1] for w in u["det18"]["delete"].values())>0)
    print("November",nov)
    print("October",oct_tests)
    assert not all(oct_tests.values())
    if not include_reserve:
        return
    counts("reserve")
    r=read("reserve")
    t=records("reserve_ledger")
    assert len(t)==len(x)*6 and not t.duplicated(["date","arm","ogle"]).any()
    for (day,arm),d in t.groupby(["date","arm"]):
        assert set(x.ogle)==set(d.ogle)
        a=r[day][arm]
        p=d[(d.status=="usable")&(d.group=="primary")]
        compare(score(p),a["primary"])
        compare(score(p,False),a["unadjusted"])
        compare(score(p[~p.in_reduction]),a["outside_reduction"])
        iv=uncertainty(p,"det18")
        np.testing.assert_allclose(iv["ci"],a["det18"]["ci"],atol=1e-8)
        gates=dict(count=len(p)>=50,detectors=p.det18.nunique()>=8,
                   improvement=score(p)["gain"]>=.15,lower=iv["ci"][0][2]>0,
                   unadjusted=score(p,False)["gain"]>0,outside=score(p[~p.in_reduction])["gain"]>0,
                   controls=a["controls"]["rms"]<.08,deletion=min(v[-1] for v in iv["delete"].values())>0)
        assert a["checks"]==gates and a["passes"]==all(gates.values())
        print(day,arm,len(p),"failed",[k for k,v in gates.items() if not v])
    assert r["reserved_pass"]==all(r[d]["locked"]["passes"] for d in ["2026-11-09","2026-11-10"])
    print("Both reserved blocks pass:",r["reserved_pass"])


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--original-only",action="store_true")
    check(not p.parse_args().original_only)
