"""Control catalogue for a secondary test of the observing window and direction."""
from excess import load
from periods import SID
from census import np,pd,save,unit


def main():
    d=load()
    x=d[d.flag].sort_values("source_id")
    assert len(x)==13
    c=d[(d.group=="new")&d.factor.eq(1)&(abs(d.period4/d.current-1)<.0001)&
        d.depth_i.gt(.05)&~d.near].copy()
    records=[]
    matches=[]
    used=set()
    for a in x.itertuples():
        records.append(dict(ogle=a.ogle,paired=a.ogle,role=a.group,rank=0,
                            first=a.period4,second=a.current))
        t=c[c.area.eq(a.area)&c.kind.eq(a.kind)&~c.ogle.isin(used)].copy()
        t["degrees"]=np.degrees(2*np.arcsin(np.linalg.norm(unit(t.ra,t.dec)-unit(a.ra,a.dec),axis=1)/2))
        t["score"]=((t.phot_g_mean_mag-a.phot_g_mean_mag)/.5)**2
        t["score"]+=(np.log(t.period4/a.period4)/.3)**2
        t["score"]+=(np.log(t.depth_i/a.depth_i)/.45)**2
        t["score"]+=(t.degrees/5)**2
        t=t.sort_values(["score","source_id"])
        t=t.head(4)
        assert len(t)==4
        for k,b in enumerate(t.itertuples(),1):
            # Observe how reliably each method prefers an agreed clock to a
            # deliberately displaced one. Mirror the direction of the target.
            daily=2/abs(2/b.period4-np.sign(a.signed)*SID)
            used.add(b.ogle)
            records.append(dict(ogle=b.ogle,paired=a.ogle,role="control",rank=k,
                                first=b.period4,second=daily))
            matches.append(dict(ogle=b.ogle,paired=a.ogle,rank=k,distance=b.score,degrees=b.degrees,
                                magnitude_difference=b.phot_g_mean_mag-a.phot_g_mean_mag,
                                depth_ratio=b.depth_i/a.depth_i,period_ratio=b.period4/a.period4))
    z=pd.DataFrame(records).merge(d,on="ogle",validate="one_to_one")
    assert len(z)==65 and z.source_id.is_unique
    save(z["ogle paired role rank source_id area kind ra dec phot_g_mean_mag bp_rp max_i max_v depth_i depth2_i first second current frequency_error".split()],"season_roster")
    save(pd.DataFrame(matches),"season_matches")


if __name__=="__main__":
    main()
