"""Independent offline audit. No network or raw archive files required."""
from decimal import Decimal as D, ROUND_CEILING
from pathlib import Path
import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import SkyCoord, search_around_sky

HERE = Path(__file__).resolve().parent


def read(name):
    return pd.read_csv(HERE/(name+".csv"))


def centres(start,end,period,epoch,phase):
    # Calendar intersection by advancing from the beginning of the valid interval.
    # The production code instead rounds the cycle closest to the visit midpoint.
    first,last,p,t,f = [D(str(v)) for v in (start,end,period,epoch,phase)]
    n = ((first+D(1)/12-t)/p-f).to_integral_value(rounding=ROUND_CEILING)
    predicted = t+(n+f)*p
    if predicted<=last-D(1)/12:
        return float(predicted)
    return None


def schedules():
    x = read("forecasts")
    assert len(x)==6010 and not x.duplicated(["ogle","visit"]).any()
    assert set(x.visit)=={"early","late"}
    watches = read("watches").set_index(["ogle","phase"])
    assert len(watches)==410 and watches.index.is_unique
    pos = read("event_neighbours")
    events = read("events").set_index("id")
    match = pos[pos.accepted].set_index("ogle").id.to_dict()
    result = {}
    for date,n in [("late",648),("early",216)]:
        q = x[x.visit==date]
        assert q.reserved.sum()==27
        good = (~q.reserved)&(q.file=="ecl")&(q.depth1>0)&(q.P>=2)&(q.core>=.95*n)
        assert (good==q.status.eq("eligible")).all()
        for label,f in [("primary",0),("minus",-.25),("plus",.25),("half",.5)]:
            assert (~q.loc[~good,label]).all()
            total = hit = 0
            for a in q[good].itertuples():
                z = centres(a.start,a.end,a.P,a.T0,f)
                assert (z is not None)==getattr(a,label)
                if z is None:
                    continue
                total += 1
                assert abs(z-getattr(a,label+"_hjd"))<2e-8
                if date=="late":
                    w = watches.loc[(a.ogle,label)]
                    assert abs(w.predicted-z)<2e-8
                    when = events.loc[match[a.ogle],"hjd"] if a.ogle in match else np.nan
                    yes = abs(when-z)*24<=2
                    assert bool(yes)==w.hit
                    hit += int(yes)
            result[date+"_"+label] = (hit if date=="late" else None,total)
    assert [v[1] for v in result.values()]==[109,105,108,88,20,18,14,18]
    assert [v[0] for v in result.values()][:4]==[54,0,0,28]
    print("Recomputed watches",result)


def sky():
    x,y = read("forecasts"),read("event_inventory")
    x = x[(x.visit=="late")&~x.reserved&(x.file=="ecl")].reset_index(drop=True)
    y = y[~y.masked].reset_index(drop=True)
    assert len(y)==2062 and y.unnamed.sum()==1842
    a,b = [SkyCoord(t.ra.to_numpy()*u.deg,t.dec.to_numpy()*u.deg) for t in (x,y)]
    ii,jj,sep,_ = search_around_sky(a,b,2*u.arcsec)
    ab = a.match_to_catalog_sky(b)[0]
    ba = b.match_to_catalog_sky(a)[0]
    table = read("event_neighbours").set_index(["ogle","id"])
    assert len(ii)==len(table)==220
    for i,j,d in zip(ii,jj,sep.arcsec):
        r = table.loc[(x.ogle.iloc[i],y.id.iloc[j])]
        assert abs(r.sep-d)<1e-6
        assert r.accepted==(ab[i]==j and ba[j]==i and d<=.5)
    assert table.accepted.sum()==208
    assert (table.accepted & table.unnamed).sum()==4
    p = read("periodic_inventory")
    assert len(p)==17468 and p.id.is_unique and p.unnamed.sum()==16978 and p.masked.sum()==6
    z = read("periodic_neighbours")
    yes = z.new_class & z.unnamed & (np.minimum.reduce(
        [abs(z.P_h/(24*z.P*h)-1) for h in [.5,1,2]])<=.01)
    assert np.array_equal(yes,z.lead) and yes.sum()==1
    assert set(z[z.lead].ogle)=={"OGLE-LMC-ECL-48481"}
    print("Independent spherical search and periodic screen OK")


def clocks():
    data = read("clock_pairs")
    alternate = read("alternating_watches").set_index("ogle")
    assert len(data)==478 and data.ogle.is_unique and (data.ogle==data.legacy).all()
    assert data.id.notna().sum()==60
    for k in ("old","new"):
        for a in data.itertuples():
            p,t = (a.P,a.T0) if k=="new" else (a.old_P,a.old_T0)
            for alt in (False,True):
                z = centres(a.start,a.end,p/(2 if alt else 1),t,0)
                expected = z is not None and abs(a.hjd-z)*24<=2
                row = alternate.loc[a.ogle] if alt else a
                assert getattr(row,k+"_watch")==bool(z is not None)
                assert getattr(row,k+"_hit")==bool(expected)
    assert data[["old_watch","old_hit","new_watch","new_hit"]].sum().tolist()==[79,19,80,40]
    assert alternate[["old_watch","old_hit","new_watch","new_hit"]].sum().tolist()==[162,35,144,58]
    trials = read("phase_trials")
    assert len(trials)==9999
    for k,n in [("common",89),("independent",0)]:
        assert (trials[k]>=54/109-1e-12).sum()==n
    assert len(read("shifted_positions"))==256
    assert len(read("shifted_scores"))==256
    q = read("secondary_test")
    assert len(q)==60 and q.stable.sum()==49 and q.displaced.sum()==18
    assert q.abs_residual_h.notna().sum()==58 and q.abs_residual_h.le(2).sum()==58
    assert set(q[q.new_either_h.abs()>2].ogle)=={"OGLE-LMC-ECL-13272","OGLE-LMC-ECL-13314"}
    s = read("seasons")
    assert len(s)==419 and s.total.sum()==2145270
    assert len(read("historical"))==4*419
    print("Old and updated clocks, both eclipse conventions, controls and optical histories OK")


if __name__=="__main__":
    schedules()
    sky()
    clocks()
