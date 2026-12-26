"""Independently recompute the reported windows and localization checks offline."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE/(name+".json")).read_text(encoding="utf-8"))


def inspect_cache():
    from field import xy
    from frames import load, CACHE
    for file, digest in read("coverage")["sha256"].items():
        assert hashlib.sha256((CACHE/file).read_bytes()).hexdigest() == digest
    for stage in ("early","late","extra","color"):
        counts = Counter()
        if stage in ("late","extra"):
            t = read("validation" if stage == "late" else "extra")["primary"]
        for i,(r,d,q,e) in enumerate(load(stage)):  # validates each plane's SHA-256
            if stage in ("early","color"):
                continue
            p = xy(r,np.asarray(t["positions"][0]))+t["shifts"][i]
            y,x = np.where((q&3)!=0)
            for u,v in zip(x,y):
                if np.linalg.norm(p-[u,v])<2.6:
                    counts[(int(u+r["origin"][0]),int(v+r["origin"][1]),int(q[v,u]))]+=1
        assert counts == ({(1985,462,32785):46} if stage=="late" else {})
    print("All 167 cutouts verified. Recovered the single repeated detector defect.")


def check():
    info = read("coverage")
    assert info["counts"] == dict(with_margin=1399,both_epochs=754,individual_screen=27)
    assert info["flagged"]==113 and info["covered"]==1 and len(read("timing"))==27
    seen = set()
    for stage,n in zip(("early","late","extra","color"),(26,75,48,18)):
        items = read("frames_"+stage)
        keys = {r["dataset"] for r in items}
        assert len(keys)==len(items)==n and seen.isdisjoint(keys)
        seen.update(keys)
    a,b = np.asarray(read("field_early")["positions"][:2])
    assert .617 < np.linalg.norm(a-b) < .619
    first,extra,stress = map(read,("validation","extra","stress"))
    assert first["other_binary"]["depths"][2]>.5
    assert max(map(abs,first["other_binary"]["depths"][:2]))<.004
    jobs = read("selection")["jobs"]
    assert [j["index"] for j in jobs]==[r["index"] for r in read("frames_extra")]
    assert min(j["clearance"] for j in jobs)>=2.65
    roles = np.asarray([j["role"] for j in jobs])
    for k,name in enumerate(("primary","secondary")):
        s,t = first[name],extra[name]
        assert (s["valid_eclipse"],s["valid_baseline"])==((5,4)[k],9)
        assert not s["checks"]["events"] and s["radii"]["2.1"]["depth"][0] is None
        for test in (s,t):
            pos = np.array(test["image"]["position"])
            assert np.linalg.norm(pos-a)<.01 and np.linalg.norm(pos-b)>.60
            assert test["checks"]["position"] and not test["checks"]["apertures"]
        assert all(v for c,v in t["checks"].items() if c!="apertures")
        for radius in ("1.5","2.1","2.7"):
            f = np.asarray(t["radii"][radius]["light"],float)[:,:2]
            ok = np.isfinite(f).all(1)
            on,off = roles==name,roles=="baseline"
            if radius=="2.7":
                assert ((ok&on).sum(),(ok&off).sum())==((5,7)[k],9)
                assert t["radii"][radius]["depth"][0] is None
                continue
            if radius=="2.1":
                assert ok.all() and on.sum()==(11,14)[k] and off.sum()==23
            f = np.column_stack([f,f.sum(1)])
            depth = 1-np.nanmedian(f[on],axis=0)/np.nanmedian(f[off],axis=0)
            np.testing.assert_allclose(depth[:2],t["radii"][radius]["depth"][:2])
            assert depth[0]>.24 and abs(depth[1])<.005
            if radius=="2.1":
                np.testing.assert_allclose(depth[2],stress[name]["combined"])
                assert .38 < depth[2]/depth[0] < .41
        assert max(z["offset"] for z in stress[name]["split"])<.017
    inj = stress["injections"]
    assert Counter(i["which"] for i in inj)=={0:24,1:24}
    assert all(i["which"]==i["nearest"] and i["error"]<.01 for i in inj)
    for rows in read("astrometry").values():
        assert len(rows)==6 and min(r["n"] for r in rows)>=21
        assert max(np.linalg.norm(r["bias"]) for r in rows)<.012
    for band,ratio in zip(("f062","f087","f146"),(.723,1.068,1.624)):
        series = read("multiband")[band]
        f = np.asarray(series["legacy_over_current"]["2.1"],float)
        assert len(series["centers"])==6 and np.isfinite(f).sum()==5
        assert abs(np.nanmedian(f)-ratio)<.001
    c = read("colors")
    assert (c["both_bands"],c["at_least_as_blue"])==(55029,43)
    for width,w in c["systems"]["OGLE-LMC-ECL-31706"].items():
        for key in ("primary_excess","secondary_excess"):
            lo,_,hi = w["statistics"][key]["interval"]
            if key=="secondary_excess" and width=="0.035":
                assert lo<0<hi  # the wider window admits zero color excess
            else:
                assert lo>0
    print("Verified localization, dilution and color checks. Both full photometric tests remain failed.")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable integrity checks")
    p = argparse.ArgumentParser()
    p.add_argument("--cache",action="store_true")
    check()
    if p.parse_args().cache:
        inspect_cache()
