"""Measure the catalogue relation only after the scored plan at 4708d8f.

Compatibility and ground table semantics follow the pilot in e9a8763.
"""
import io
from census import HERE,BOXES,OCVS,SOURCES,PRIOR,get,save,np,pd
from release4 import table,intervals,SHIFT

SID=1.00273790935
WIDTH=.0002
SHIFTS=.0005*np.r_[np.arange(-100,0),np.arange(1,101)]
NORMAL=(1.,.5,2.)
BROAD=NORMAL+(1.5,2/3,3.,1/3,4.,.25)


def factor(numerator,reference,factors=NORMAL,tolerance=.01):
    """Return matching ratio, 0 for disagreement and NaN for an absent period."""
    ratio=np.asarray(numerator)/np.asarray(reference)
    assert np.all((ratio>0)|np.isnan(ratio))
    result=np.where(np.isfinite(ratio),0.,np.nan)
    for k in factors:
        result=np.where(abs(ratio/k-1)<=tolerance+1.e-14,k,result)
    return result


def number(s):
    if not s.strip() or s.strip() in ("-", "---"):
        return np.nan
    return float(s)


def ground():
    rows=[]
    for area in BOXES:
        url=OCVS+area+"/ecl/ecl.dat"
        lines=get(area+"_iv_periods.dat",url).decode("latin1").splitlines()
        for line in lines:
            a=line.split()
            rows.append(dict(ogle=a[0],max_i=number(a[1]),max_v=number(a[2]),
                             current=number(a[3]),hjd=number(a[4]),depth_i=number(a[5]),depth2_i=number(a[6])))
    t=pd.DataFrame(rows)
    assert len(t)==67971 and t.ogle.is_unique
    return t


def solutions():
    from census import ogle
    stars=ogle()
    q=stars[stars.ogle.str.contains("-ECL-")]
    tests=[f"(source_id BETWEEN {a<<SHIFT} AND {((b+1)<<SHIFT)-1})" for a,b in intervals(q)]
    sql=("SELECT source_id,frequency,frequency_error,global_ranking,model_type,"
         "frequency_rv_consistency_flag FROM gaiadr4.vari_eclipsing_binary WHERE ")
    t=table(sql+" OR ".join(tests),"solutions")
    assert len(t)==49770 and t.source_id.is_unique
    t["period4"]=1/t.frequency.where(t.frequency.gt(0))
    return t


def select(x,nu=2,nv=2,center=SID,width=WIDTH,broad=False):
    u=nu*x.frequency.to_numpy()
    v=nv/x.current.to_numpy()
    dif=np.abs(u-v)
    total=u+v
    allowed=x.broad.eq(0) if broad else x.factor.eq(0)
    return allowed.to_numpy()&((abs(dif-center)<=width)|(abs(total-center)<=width))


def main():
    d=pd.read_csv(HERE/"positions4.csv",dtype={"source_id":str})
    old=pd.read_csv(io.BytesIO(get("previous.csv",PRIOR+"verdicts.csv")),
                    dtype={"source_id":str,"dr4":str})
    d["group"]=np.select([d.roman_box,d.ogle.isin(old.ogle)],["roman","rapid"],default="new")
    assert d.group.value_counts().to_dict()==dict(new=22232,roman=390,rapid=4215)
    assert not d.loc[d.group.eq("new"),"source_id"].isin(old.dr4).any()
    v=d.merge(solutions(),on="source_id",validate="one_to_one").merge(ground(),on="ogle",validate="one_to_one")
    assert len(v)==26837
    v["factor"]=factor(v.period4,v.current)
    v["broad"]=factor(v.period4,v.current,BROAD)
    v["u"]=2*v.frequency
    v["v"]=2/v.current
    v["signed"]=v.u-v.v
    v["difference"]=abs(v.signed)
    v["reflected"]=v.u+v.v
    v["residual"]=v.difference-SID
    v["sum_residual"]=v.reflected-SID
    v["near"]=v.residual.abs().le(WIDTH)|v.sum_residual.abs().le(WIDTH)
    v["flag"]=select(v)
    assert v.flag.equals(v.near&v.factor.eq(0))
    v["solar"]=select(v,center=1.)
    v["half_width"]=select(v,width=WIDTH/2)
    v["twice_width"]=select(v,width=WIDTH*2)
    v["broad_flag"]=select(v,broad=True)
    for a,b in [(1,2),(2,1),(1,1)]:
        v[f"flag_{a}{b}"]=select(v,nu=a,nv=b)
    v["side_counts"]=np.stack([select(v,center=SID+s) for s in SHIFTS]).sum(axis=0)
    v=v.sort_values("source_id").reset_index(drop=True)
    demo=v[v.ogle.isin(pd.read_csv(HERE/"pilot.csv").ogle)]
    assert len(demo)==10 and demo.flag.sum()==7
    keep=["source_id","ogle","group","frequency","frequency_error","global_ranking","model_type",
          "frequency_rv_consistency_flag","period4","current","hjd","max_i","max_v","depth_i","depth2_i",
          "factor","broad","signed","reflected","residual","sum_residual","near","flag","solar","half_width",
          "twice_width","broad_flag","flag_12","flag_21","flag_11","side_counts"]
    save(v[keep],"clocks")
    save(v[v.near|v.solar|v.twice_width|v.flag_12|v.flag_21|v.flag_11],"candidates")
    save(pd.DataFrame(SOURCES),"period_sources")
    print(v.groupby(["group","area"])[["flag","near","side_counts","solar","half_width","twice_width",
          "broad_flag","flag_12","flag_21","flag_11"]].sum().to_string())
    print(v[v.flag].groupby(["group","kind"]).phot_g_mean_mag.agg(["size","min","max"]).to_string())
    print("Periods missing",v.factor.isna().sum())


if __name__=="__main__":
    main()
