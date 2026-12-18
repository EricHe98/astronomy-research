"""Offline consistency checks, including independent regressions on released rows."""
import json
import re
from pathlib import Path
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
STAR="2080063931448749824"


def read(name):
    return pd.read_csv(HERE/(name+".csv"),dtype={"source":str,"Source":str})


def info(name):
    return json.loads((HERE/(name+".json")).read_text())


def audit():
    w=read("windows")
    assert len(w)==289 and w.fileSetName.is_unique and w.block.nunique()==9
    assert len(read("wise_files"))==36 and len(read("aperture_files"))==18
    assert info("prior")["allwise_p3as_psd"]["sources"][0]["var_flg"]=="86nn"
    assert len(read("disk_cases"))==24 and len(read("context"))==16
    for band,usable,expected in [("F213",31,[4,2]),("F184",27,[3,2])]:
        u=w[w.optical_element==band]
        assert len(u)==36 and u.out.sum()==usable
        p=read(band+"_photometry")
        assert len(p)==36*18*2 and info(band+"_calibration")["pass"]
        for tag in ["controls","target"]:
            files=info(band+"_"+tag+"_files")
            assert {z["file"] for z in files}==set(u.fileSetName)
            assert all(len(z["data_sha"])==len(z["dq_sha"])==64 for z in files)
        s=read(band+"_slopes")
        assert s[s.source==STAR].amplitude.isna().all()
        for ring,n in zip([5,10],expected):
            d=p[(p.source==STAR)&p.out&(p.ring==ring)&p.usable&p.relative.notna()]
            assert (d.groupby("block").size()>=2).sum()==n
    assert not (HERE/"F158_target_files.json").exists()
    m=info("mask_advance")
    assert m["ordinary"]["passed"] and not m["pass"]
    masked=read("F158_slopes")
    assert STAR not in set(masked.source)
    a=masked[(masked.ring==5)&(masked.test=="F184")].dropna(subset=["amplitude"])
    assert len(a)==16 and (a.amplitude<0).all()
    assert np.isclose(a.amplitude.abs().quantile(.9),m["F184"]["p90"])
    assert np.isclose(a.scatter.median(),m["F184"]["scatter"])
    bud=info("budget")
    for band,n in [("w1",273),("w2",267)]:
        t=read(band+"_target")
        assert len(t)==664 and t[t.survey=="neo"].obs.nunique()==595
        d=t[(t.survey=="neo")&t.usable&t.outside]
        d=d[d.groupby("season").obs.transform("size")>=2]
        assert len(d)==n and d.season.nunique()==20
        x=-.5*np.cos(2*np.pi*d.phase.to_numpy())
        # Explicit season columns rather than subtracting group means.
        a=np.column_stack([x,pd.get_dummies(d.season,dtype=float).values])
        f=10**(-.4*d.mag)
        y=f/f.groupby(d.season).transform("mean")
        b=np.linalg.lstsq(a,y,rcond=None)[0][0]
        assert np.isclose(b,bud[band]["amplitude"],atol=1e-8)
        assert bud[band]["working_range"][0]>0
        t=read(band+"_tests")
        c=t[(t.survey=="neo")&(t.source!=STAR)&(t.epochs>=10)]
        assert len(c)==16 and np.isclose(c.amplitude.abs().quantile(.95),bud[band]["control_p95"])
        assert info(band+"_control")["randomized"]["as_large"]==0
        per=read("seasons")
        ss=per[(per.survey=="neo")&(per.band==band)]
        assert len(ss)==21 and ss.n.sum()==n and (ss.amplitude>0).sum()==20
        p=read("phase_bins")
        assert p[p.band==band].n.sum()==n
        g=read("growth")
        r=g[(g.band==band)&(g.source==STAR)].set_index("variant")
        assert r.loc["clear","n"]==0
        z=read(band+"_apertures")
        q=z[(z[["q1","q2","q3"]]<=3).all(axis=1)].dropna(subset=["ap1","ap2","ap3"])
        q=q[q.groupby("season").obs.transform("size")>=2]
        v=-.5*np.cos(2*np.pi*q.phase)
        dx=v-v.groupby(q.season).transform("mean")
        margin=dx@(q.ap1-.5*q.ap3)/(dx@dx)
        assert np.isclose(margin,r.loc["allow_bad","margin"])
        assert len(q)==r.loc["allow_bad","n"]
        assert 7000<info("disk")[band]["standard"]["day_k"]<13000
    # Exhaustive numerical check of the stated angular inequality on a fine grid.
    for d in np.linspace(5.501,13,160):
        rho=np.linspace(.01,d+5.5,5000)
        def angle(radius):
            return np.arccos(np.clip((d*d+rho*rho-radius**2)/(2*d*rho),-1,1))
        assert np.max(2*angle(5.5)-angle(11))<1e-9
    for name in ["light","masks","location"]:
        assert (HERE/(name+".png")).read_bytes()[:8]==b"\x89PNG\r\n\x1a\n"
    for f in HERE.glob("*.md"):
        for dest in re.findall(r"\]\(([^)]+)\)",f.read_text(encoding="utf8")):
            if not dest.startswith(("http","#")):
                assert (HERE/dest.split("#")[0]).exists(),(f.name,dest)
    print("OK: orbit, sampling, signed amplitudes, control failures, spatial contrasts, field, figures and local links")


if __name__=="__main__":
    audit()
