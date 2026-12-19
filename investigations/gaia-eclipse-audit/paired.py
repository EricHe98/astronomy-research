"""How much of a published model survives on the same Gaia transits?"""
from catalogues import np,pd,read,save
from optical import width,curve,load_epochs,CUT,OLD_END
from dr3_download import data3


def original(frame=None):
    d=(data3() if frame is None else frame).drop_duplicates()
    assert d.transit_id.str.fullmatch("[0-9]+").all()
    assert not d.duplicated(["source_id","transit_id"]).any()
    for key in ["rejected_by_photometry","variability_flag_g_reject"]:
        assert d[key].isin([True,False]).all()
    cols=["g_transit_time","g_transit_mag","g_transit_flux","g_transit_flux_error"]
    d["numeric"]=np.isfinite(d[cols]).all(axis=1)&d.g_transit_flux.gt(0)&d.g_transit_flux_error.gt(0)
    d["main"]=d.numeric & ~d.variability_flag_g_reject
    d["strict"]=d.main & ~d.rejected_by_photometry
    assert d.loc[d.numeric,"g_transit_time"].max()<CUT
    return d.sort_values(["source_id","g_transit_time"])


def coefficient(x,y):
    if len(x)<2:
        return np.nan
    v=x-x.mean()
    return v@(y-y.mean())/(v@v) if v@v>1.e-12 else np.nan


def prediction(a,t):
    return curve(a,((t-a.reference_time)*a.frequency)%1)


def contrast(a,d,h,rule):
    b=d[d[rule]]
    x=h[h.main & h.old]
    newer=h[h.main & h.new]
    i=b[["transit_id","g_transit_time","g_transit_mag"]].merge(
        x[["transit_id","g_obs_time","g_mag","multi","flag_count"]],
        on="transit_id",validate="one_to_one")
    delay=(i.g_obs_time-i.g_transit_time).abs()*86400
    matched=delay.le(60)
    pair=i[matched]
    t=pair.g_transit_time.to_numpy()
    # Keep the same nominal model value for both reductions of a given transit.
    m=prediction(a,t)
    y=pair.g_transit_mag.to_numpy()
    z=pair.g_mag.to_numpy()
    n=len(pair)
    blocks=len(np.unique(np.floor((t-CUT)/90)))
    y3=coefficient(m,y)
    y4=coefficient(m,z)
    model_width=width(m)
    usable=n>=20 and n>=.7*len(b) and blocks>=4 and model_width>=.5*a.width
    ynew=coefficient(prediction(a,newer.g_obs_time.to_numpy()),newer.g_mag.to_numpy())
    w3,w4=width(y),width(z)
    return dict(source_id=a.source_id,rule=rule,total=len(d),numeric=d.numeric.sum(),
                fit_input=len(b),old_reprocessed=len(x),id_pairs=len(i),dt_failed=(~matched).sum(),
                dt_max_s=delay.max(),shared=n,not_paired3=len(b)-n,not_paired4=len(x)-n,
                fraction=n/len(b) if len(b) else np.nan,blocks=blocks,
                full_original=width(b.g_transit_mag),full_reprocessed=width(x.g_mag),
                sampled_width=model_width,well_sampled=usable,width3=w3,width4=w4,
                delta_width=w4-w3,delta_photometry_width=width(z-y),
                coefficient3=y3,coefficient4=y4,coefficient_change=y4-y3,
                coefficient_new=ynew,n_new=len(newer),multi_ipd=pair.multi.sum(),
                flag_majority=pair.flag_count.ge(5).sum())


def main():
    q=read("targets").merge(read("target_models"),on="source_id",validate="one_to_one")
    s=q.merge(read("links")[["source_id","dr4"]],on="source_id",validate="one_to_one")
    d=original()
    h=load_epochs()
    earlier=dict(list(d.groupby("source_id")))
    current=dict(list(h.groupby("dr4")))
    rows=[]
    for a in s.itertuples():
        old=earlier[a.source_id]
        fresh=current.get(a.dr4,h.iloc[:0])
        assert not set(old.transit_id).intersection(fresh.loc[fresh.new,"transit_id"])
        for rule in ["main","numeric","strict"]:
            rows.append(contrast(a,old,fresh,rule))
    z=pd.DataFrame(rows)
    assert len(z)==3*len(q)
    save(z,"paired")
    g=read("targets").merge(z[z.rule=="main"],on="source_id",validate="one_to_one")
    print("Pairs, clock discrepancies",g[["shared","dt_failed"]].sum().to_dict())
    for k in ["primary","positive"]:
        a=g[g[k] & g.well_sampled]
        print(k,len(a),"of",g[k].sum())
        print(a[["width3","width4","delta_width","coefficient3","coefficient4","coefficient_new"]].median().round(4))


if __name__=="__main__":
    main()
