"""Offline arithmetic tests. These supply no evidence about stellar variability."""
from types import SimpleNamespace
import numpy as np
from epochs import read
from scores import pd,flagged,START,END,model,score,slope,blocks,table,original,recent


def test_slope():
    x=np.array([.8,1.,2.,1.1,1.15,2.8])
    for y in (x+.3,13.-2*x,1/x):
        ref=np.linalg.lstsq(np.column_stack([np.ones(len(x)),x]),y,rcond=None)[0]
        np.testing.assert_allclose(slope(x,y),ref[1])
    assert np.isnan(slope(x[:1],x[:1])) and np.isnan(slope(x*0,x))
    assert blocks(START+np.array([-90.,-.1,.5,89.8,90.]))==3
    assert flagged("[0,64,128,192,0,0,0,0,0,0,128,64]")==3
    assert np.isnan(flagged("missing"))


def test_assignment():
    v=table()
    a=next(v[v.uniform_rms.between(.10,.14)].itertuples())
    t=START-920+np.arange(48)*17.52
    u=START+10+np.arange(48)*19.36
    n=len(t)
    origin=model(a,t)
    y=model(a,u)
    o=pd.DataFrame(dict(g_transit_time=t,g_transit_flux=1000.,g_transit_mag=origin+1.,
                        g_transit_flux_error=1.,n_ccd=9,af_reject=0,variability_flag_g_reject=False,
                        transit_id=np.arange(n).astype(str),source_id=a.source_id))
    o.loc[1,"af_reject"]=5
    o.loc[2,"n_ccd"]=4
    o=original(o)
    assert o.main.sum()==n and o.strict.sum()==n-2
    h=pd.DataFrame(dict(source_id=a.source_id,g_n_obs=8,g_flux=2000.,g_flux_error=2.,g_mag=np.r_[.7*origin+3.,-.2*y+2.],
                        phot_ccd_proc_flags="[0,0,0,0,0,0,0,0,0,0,0,0]",g_obs_time=np.r_[t+1/86400,u],
                        transit_id=np.arange(2*n).astype(str)))
    h.loc[0,"g_n_obs"]=0
    h.loc[n,"phot_ccd_proc_flags"]="[0,64,64,64,64,64,0,0,0,0,0,0]"
    c=SimpleNamespace(gfov_mag=[0.,40.],AdditionalFluxError=[1.,1.])
    h=recent(h,c)
    assert h.main.sum()==2*n-1 and h.strict.sum()==2*n-2 and h.numeric.sum()==2*n
    assert h.old.sum()==n and h.new.sum()==n
    p=o.merge(h[h.old],on=["source_id","transit_id"],suffixes=("3","4"))
    p["dt"]=abs(p.g_transit_time-p.g_obs_time)*86400
    p["on_time"]=p.dt.le(60)
    p.loc[1,"on_time"]=False
    result=score(a,o,h,p,"main")
    assert result["pairs"]==n-2 and result["missed_time"]==1 and result["later_used"]==n
    np.testing.assert_allclose([result[k] for k in ["original","reprocessed","ratio","later"]],[1.,.7,.7,-.2])
    assert result["eligible"] and not result["stable"]
    absent=score(a,o,h.iloc[:0],p.iloc[:0],"main")
    assert not absent["paired_ok"] and not absent["later_ok"] and absent["pairs"]==0
    assert np.isnan(absent["later"])
    h.loc[h.new,"main"]=False
    assert not score(a,o,h,p,"main")["eligible"]


def roster():
    x=read("positions")
    l=read("links")
    assert len(x)+len(read("distant"))==25332
    assert not x.loc[x.seen,"clean"].any()
    assert x.groupby("area").legacy.sum().to_dict()=={"lmc":1645,"smc":699}
    assert l.source_id.is_unique and len(l)==5547 and l.dr4.dropna().is_unique
    assert len(l.query("status=='retrieve'"))==5534
    assert set(l.source_id)==set(x.loc[x.eclipse|x.pulsator,"source_id"])
    q=read("literature")
    assert q.loc[q.legacy,"in_literature"].all() and q.loc[q.legacy,"prior_ogle"].sum()==2340
    assert len(q[~q.legacy&~q.pulsator&~q.in_literature])==2085
    t=read("pilot")
    assert not t.source_id.isin(l.source_id).any()


if __name__=="__main__":
    test_slope()
    test_assignment()
    roster()
    print("PASS arithmetic, flags, missing data and locked roster")
