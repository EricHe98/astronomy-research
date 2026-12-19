"""Offline consistency and regression checks for the dated science snapshot."""
import json
import re
from pathlib import Path
import numpy as np
import pandas as pd
from basics import read,HERE
from fitting import fit
from predictions import contrast,invert
from physics import temperature


def close(a,b,eps=.00005):
    np.testing.assert_allclose(a,b,rtol=0,atol=eps)


def arithmetic():
    rng=np.random.default_rng(401)
    p=rng.random(620)
    blocks=np.arange(len(p))//31
    f=1-.053*np.cos(2*np.pi*p)-.12*np.cos(4*np.pi*p)+.045*np.sin(2*np.pi*p)+.03*np.cos(6*np.pi*p)
    e=.02*np.ones(len(p))
    a=fit(p,f,e,blocks)[0]["A"]
    close(a,.023/.24,1.e-10)
    close(fit(p,5*f+2+rng.normal(size=20)[blocks],5*e,blocks)[0]["A"],a,1.e-10)
    close(fit(p+.5,f,e,blocks)[0]["A"],-a,1.e-10)
    for q in (.8,.97,1.08):
        ar=contrast(6300,q,.62)
        aw=contrast(6300,q,3.35)
        close(invert(6300,ar,.62),q,1.e-9)
        close(temperature(ar,aw,6300),q,1.e-9)


def gaia():
    g=read("gaia_inventory").set_index("KIC")
    assert len(read("gaia_matches"))==105
    assert len(g)==g.source_id.nunique()==91 and g.has_epoch_photometry.all()
    files=read("gaia_files").set_index("KIC")
    assert files.batch.nunique()==23 and files.sha256.str.fullmatch("[0-9a-f]{64}").all()
    assert files.dr4.equals(g.source_id)
    counts=read("gaia_counts").set_index("KIC")
    assert files.n.equals(counts.records)
    assert (counts[["invalid","window","saturation","precision","metadata","use"]].sum(axis=1)==counts.records).all()
    assert counts[["records","paired","use","strict"]].sum().to_list()==[8082,7448,7436,5370]
    c=read("gaia_colours").set_index("KIC")
    assert c.n.equals(counts.use) and c.dr4.equals(g.source_id)
    assert set(c.index[c.gate=="clock"])=={4244929,8108785}
    assert set(c.index[c.gate=="depth"])=={9030509,9151972,10861842}
    gate=c.frequency.notna()&(c.n>=40)&(c.blocks>=10)&(c.cond<=6)&(c.b1+c.b2>.15)&(c.r1+c.r2>.15)
    for col in ["one","two","up","down"]:
        gate&=(c[col]>=3)&(c[col+"_clusters"]>=2)
    assert gate.equals(c.gate.eq("pass"))
    v=read("gaia_results").set_index("KIC")
    assert set(v.index)==set(c.index[gate])
    close(v.bp,(v.b1-v.b2)/(v.b1+v.b2),1.e-8)
    close(v.rp,(v.r1-v.r2)/(v.r1+v.r2),1.e-8)
    close(v.contrast,v.bp-v.rp,1.e-8)
    q=read("gaia_predictions").query("model=='CK40' and shift==0").set_index("KIC")
    assert set(q.index)==set(c[c.included].index)
    close(v.pred,q.contrast.reindex(v.index),1.e-8)
    assert not v.index.duplicated().any()
    assert v.groupby("group").size().to_dict()==dict(unequal=19,similar=32,intermediate=35)
    t=read("gaia_stress").set_index("test")
    h=read("gaia_omissions")
    assert len(h)==4623 and len(read("gaia_seasons"))==1021
    assert (h.groupby("KIC").dropped.sum()==v.n).all()
    assert (h.groupby("KIC").size()==v.blocks).all()
    j=json.loads((HERE/"gaia_budget.json").read_text())
    y=json.loads((HERE/"gaia_slow.json").read_text())
    for tag,a in v.groupby("group"):
        close(t.at["primary",tag],a.contrast.median())
        close(t.at["primary",tag],j[tag]["median"])
        assert t.at["primary",tag+"_positive"]==sum(a.contrast>0)
        assert t.at["primary",tag+"_n"]==len(a)
    close(t.excess,t.unequal-t.similar)
    z=v[v.group=="unequal"]
    assert ((z.lower<=0)&(z.upper>=0)).all()
    assert (len(z),sum(z.included),sum(z.contrast>0),sum(z.residual<0))==(19,13,12,11)
    close([z.contrast.median(),z[z.included].contrast.median(),z.pred.median(),z.residual.median()],
          [.018749,.004608,.06522,-.06046])
    assert j["unequal"]["median"]<.025
    for name in ("unequal","excess"):
        for budget in (j,y):
            assert budget[name]["low"]<0<budget[name]["high"]
    assert j["unequal_residual"]["approx"]["high"]>0
    diag=read("gaia_diagnostics").set_index("KIC")
    assert diag.index.equals(c.index) and not diag.loc[z.index,"swap"].any()
    spikes=read("gaia_spikes").set_index("KIC")
    assert spikes[["peaks","with_crowd","with_accumulation","removed"]].sum().to_list()==[38,20,32,670]
    assert (spikes.peaks>0).sum()==26
    assert spikes.at[10861842,"max_red"]>4 and spikes.at[10861842,"gate"]=="pass"
    cf=read("gaia_crowd_files").set_index("KIC")
    assert cf.dr4.equals(g.source_id) and cf.n.sum()==2105
    assert cf.batch.nunique()==23 and cf.sha256.str.fullmatch("[0-9a-f]{64}").all()
    neighbours=read("gaia_neighbours").set_index("KIC")
    assert neighbours.n.equals(c.n)
    assert neighbours[["retained","xp_on_good","flagged","above","unresolved"]].sum().to_list()==[6815,1936,1897,621,0]
    peaks=read("gaia_peak_audit")
    assert len(peaks)==38 and peaks.retained.sum()==28
    assert (peaks[["bp","rp"]].max(axis=1)>1.5).all()
    assert peaks[peaks.KIC==10861842].retained.sum()==2
    assert (v[["b1","b2","r1","r2"]].min(axis=1)<0).sum()==2


def main():
    arithmetic()
    gaia()
    inv=json.loads((HERE/"inventory.json").read_text())
    assert (inv["rows"],inv["kics"],inv["files"],inv["time_blocks"])==(2876,2863,14130,21)
    h=read("coverage")
    assert len(h)==29 and sum(h.blocks>=2)==27
    assert read("1043_blocks").filter(regex="^F").sum().sum()==785
    windows=read("roman_windows")
    assert len(windows)==40 and windows[windows.status=="controls_needed"].KIC.to_list()==[9776718]*3
    assert len(read("windows"))==288 and len(read("roman_thinning"))==24
    s=read("frame")
    assert len(s)==783 and sum(s.status=="selected")==106
    pri=read("priors")
    assert set(s[s.status=="selected"].KIC)==set(pri.KIC)
    close(pri.A,(pri.pdepth-pri.sdepth)/(pri.pdepth+pri.sdepth),1.e-9)
    assert pri.group.value_counts().to_dict()==dict(unequal=20,intermediate=36,similar=35,primary=14,separation=1)
    high=pri[pri.group=="unequal"]
    assert (high.Flag=="A").all() and high["T2/T1"].between(.952,.954).all()
    ids=read("released")
    assert len(ids)==ids.oid.nunique()==417
    assert (ids.n==ids.nobsrel).all() and (ids.clear==ids.ngoodobsrel).all()
    assert ids.n.sum()==229360 and ids.clear.sum()==205438
    count=read("optical_counts").groupby("reason").n.sum()
    assert count.sum()==ids.n.sum() and count.keep==ids.clear.sum()
    assert len(read("wise_files"))==188
    ir=read("infrared")
    assert len(ir)==376 and not ir.duplicated(["KIC","kind","band"]).any()
    w=read("wise_counts")
    keys=["KIC","kind","band"]
    kept=w[w.reason=="keep"].set_index(keys).n
    x=ir.set_index(keys)
    close(x.n+x.singletons.fillna(0),kept.reindex(x.index,fill_value=0),0.)
    z=read("pairs")
    assert z.KIC.nunique()==len(z)==94
    assert ((z.optical=="pass")&(z.w1_gate=="pass")&(z.group!="field")).equals(z.included)
    a=z[z.included]
    assert a.groupby("group").size().to_dict()==dict(unequal=14,similar=21,intermediate=23)
    close(a.change,a.r_A-a.w1_A,1.e-9)
    for tag in ("r","w1"):
        u,v=a[tag+"_d1"],a[tag+"_d2"]
        close(a[tag+"_A"],(u-v)/(u+v),1.e-9)
    b=a[a.group=="unequal"]
    assert (b.change>0).all() and b.r_n.sum()==21057 and b.w1_n.sum()==5429
    assert set(read("matched_depth").unequal)==set(b.KIC)
    assert sum(read("uncertainties").query("group=='unequal'").low<=0)==3
    assert sum(read("uncertainties").query("group=='unequal'").expanded_low<=0)==5
    t=read("challenges").set_index("test")
    f=read("case_tests").set_index("KIC")
    assert set(f.index)==set(a.KIC)
    for tag in ["unequal","intermediate","similar"]:
        values=f.loc[a[a.group==tag].KIC]
        close(t[tag+"_median"],values[t.index].median().to_numpy(),1.e-8)
        close(t[tag+"_n"],values[t.index].count().to_numpy(),0)
    close(t.difference,t.unequal_median-t.similar_median,1.e-9)
    assert (t.loc[["early","late","forward","reverse"],"unequal_n"]>=5).all()
    assert (t.loc[["early","late","forward","reverse"],"similar_n"]>=8).all()
    assert (t.loc[["early","late","forward","reverse","clean","a4","a8","abin","tight","relaxed","concurrent","thinned"],"difference"]>0).all()
    close(t.loc["main",["unequal_median","similar_median","difference"]].to_numpy(float),[.115146,.013915,.101231])
    j=json.loads((HERE/"budget.json").read_text())
    for key,col in [("unequal","unequal_median"),("difference","difference")]:
        entry=j["envelope"][key]
        close(entry["central"],t.at["main",col])
        close(entry["low"],j["resampled"][key]["low"]-entry["shift"])
        close(entry["high"],j["resampled"][key]["high"]+entry["shift"])
        assert entry["low"]>0
    g=read("atmospheres").query("group=='unequal' and model=='CK40' and shift==0")
    assert len(g)==14 and sum(g.g_residual<0)==13
    close(g.g_residual.median(),-.04817)
    close(g.delta.median(),548.939,.01)
    g=read("blue_check").query("group=='unequal' and test=='same_nights'")
    close(g.residual.median(),-.04461)
    assert len(read("inventory_audit"))==58 and len(read("completeness"))==58
    num=read("missing").query("cut=='all' and group=='unequal'").groupby("phase")[["frames","found"]].sum()
    assert num.loc["primary"].to_list()==[981,933] and num.loc["secondary"].to_list()==[951,912]
    for doc in HERE.glob("*.md"):
        text=doc.read_text(encoding="utf8")
        for ref in re.findall(r"\]\(([^)]+)\)",text):
            if ref.startswith(("https://","#")):
                continue
            assert (doc.parent/ref.split("#")[0]).exists(),(doc,ref)
    for n in ("geometry","individual","eclipses","gaia","gaia_limits","gaia_pairs"):
        assert (HERE/(n+".png")).read_bytes()[:8]==b"\x89PNG\r\n\x1a\n"
    print("PASS · 783 prior models, 91 selected pairs, 58 infrared fits, 86 Gaia fits, failed Gaia test and report links")


if __name__=="__main__":
    main()
