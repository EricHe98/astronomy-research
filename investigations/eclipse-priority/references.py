"""External clock comparison, with an explicit unknown status for each missing label."""
import numpy as np
from census import BOXES,OCVS,VIZ,get,save,SOURCES,pd
from epochs import read
from precursor import PRE
from orbits import check_frozen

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


def historical():
    p={"-source":"J/AcA/66/421/ecl","-out.all":"1","-out.max":"unlimited"}
    lines=get("old_periods.tsv",VIZ,p).decode("latin1").splitlines()
    names=[l.split("\t")[1] for l in lines if l.startswith("#Column")]
    rows=[]
    for l in lines:
        if l.startswith("#") or "OGLE-" not in l:
            continue
        d=dict(zip(names,l.split("\t"),strict=True))
        rows.append(dict(old_name=d["Star"].strip(),period2016=number(d["Per"]),
                         old_hjd=2450000+number(d["T0"]),old_depth=number(d["Depth"])))
    a=pd.DataFrame(rows)
    assert len(a)==48605 and a.old_name.is_unique
    # One zero sentinel in the source catalogue. This entry is outside the sample.
    assert a.loc[~a.period2016.gt(0),"old_name"].tolist()==["OGLE-LMC-ECL-39065"]
    a.loc[~a.period2016.gt(0),"period2016"]=np.nan
    return a


def eclipses(tag):
    rows=[]
    for area in BOXES:
        url=(PRE if tag=="iii" else OCVS)+area+"/ecl/ecl.dat"
        lines=get(area+"_"+tag+"_periods.dat",url).decode("latin1").splitlines()
        for line in lines:
            a=line.split()
            if tag=="iii":
                rows.append(dict(iii=a[0],period_iii=number(a[3]),hjd_iii=2450000+number(a[4])))
            else:
                rows.append(dict(ogle=a[0],max_i=number(a[1]),max_v=number(a[2]),
                                 current=number(a[3]),hjd=number(a[4]),depth_i=number(a[5]),depth2_i=number(a[6])))
    df=pd.DataFrame(rows)
    assert len(df)==(32259 if tag=="iii" else 67971) and df.iloc[:,0].is_unique
    return df


def pulsators():
    rows=[]
    for area,names in [("lmc",["RRab","RRc","RRd","dsct"]),("smc",["RRc","dsct"])]:
        for name in names:
            folder="dsct" if name=="dsct" else "rrlyr"
            url=OCVS+area+"/"+folder+"/"+name+".dat"
            lines=get(area+"_"+name+"_clocks.dat",url).decode("latin1").splitlines()
            for line in lines:
                a=line.split()
                rows.append(dict(ogle=a[0],pulsation=number(a[3]),pulsation_error=number(a[4]),
                                 pulsation2=number(a[11]) if len(a)>11 else np.nan,
                                 pulsation3=number(a[19]) if len(a)>19 else np.nan))
    d=pd.DataFrame(rows)
    assert d.ogle.is_unique
    return d


def label(df):
    a=df.copy()
    a["p3"]=1/a.frequency
    a["p3_err"]=a.frequency_error/a.frequency**2
    for target,tag in [("current","current"),("period2016","old"),("period_iii","third"),
                       ("period4","newer"),("pulsation","pulse"),("pulsation2","pulse2"),("pulsation3","pulse3")]:
        a["factor_"+tag]=factor(a.p3,a[target])
    a["pulse_match"]=a.pulsator & a[["factor_pulse","factor_pulse2","factor_pulse3"]].gt(0).any(axis=1)
    a["tier"]=np.select([a.factor_newer.eq(0),a.factor_newer.isna()],[0,1],2)
    a["revision"]=a.current/a.period2016-1
    a["ground_stable"]=a.legacy&a.revision.abs().le(.01)
    a["same_verdict"]=a.legacy&(a.factor_current.gt(0)==a.factor_old.gt(0))
    a["stable_ref"]=a.ground_stable&a.same_verdict
    a["core"]=a.stable_ref&a.eligible
    a["wrong"]=np.where(a.stable_ref,a.factor_current.eq(0).astype(int),np.nan)
    a["reference"]=np.select([a.pulsator,~a.legacy,~a.ground_stable,~a.same_verdict,a.wrong.eq(1)],
                              ["pulsator","current selection","revised","split verdict","disagreement"],"compatible")
    a["new_vs_current"]=factor(a.period4,a.current)
    a["third_vs_current"]=factor(a.period_iii,a.current)
    a["ratio_current"]=a.p3/a.current
    a["direct"]=factor(a.p3,a.current,(1.,))
    a["broad"]=factor(a.p3,a.current,BROAD)
    a["tight"]=factor(a.p3,a.current,tolerance=.001)
    a["alias"]=np.select([abs(a.hours/6-1)<=.01,abs(a.hours/12-1)<=.01],["6h","12h"],"other")
    a["pm"]=np.hypot(a.pmra,a.pmdec)
    a["long"]=a.current.gt(2*a.p3*1.01)&a.factor_current.eq(0)
    return a


def main():
    check_frozen()
    s=read("scores").sort_values("source_id")
    x=s[["source_id","ogle","old_name","legacy"]].copy()
    x.loc[~x.legacy,"old_name"]=np.nan
    x=x.merge(historical(),on="old_name",how="left",validate="many_to_one")
    x=x.merge(eclipses("iv"),on="ogle",how="left",validate="one_to_one")
    z=read("precursor")
    x=x.merge(z[z.matched][["source_id","iii"]],on="source_id",how="left",validate="one_to_one")
    x=x.merge(eclipses("iii"),on="iii",how="left",validate="many_to_one")
    x=x.merge(pulsators(),on="ogle",how="left",validate="one_to_one")
    assert x.period2016.notna().equals(x.legacy)
    assert x.period_iii.gt(0).sum()==1482
    assert x.current.gt(0).sum()==5421 and x.pulsation.gt(0).sum()==126
    a=s.merge(x.drop(columns=["ogle","old_name","legacy"]),on="source_id",validate="one_to_one")
    assert a.current.gt(0).equals(a.eclipse) and a.pulsation.gt(0).equals(a.pulsator)
    a=a.merge(read("literature")[["source_id","in_literature","prior_ogle","prior_catalogue"]],
              on="source_id",validate="one_to_one")
    a=a.merge(read("models")[["source_id","derived_primary_ecl_duration","derived_primary_ecl_depth_error"]],
              on="source_id",validate="one_to_one")
    a=a.merge(read("motion")[["source_id","t-16_clean","t-16_legacy"]],on="source_id",validate="one_to_one")
    save(pd.DataFrame(SOURCES),"period_sources")
    a=a.merge(read("orbits"),on="dr4",how="left",validate="many_to_one")
    assert len(a)==5547 and a.source_id.is_unique
    v=label(a)
    save(v,"verdicts")
    print(v.groupby(["area","reference"]).eligible.agg(["size","sum"]).to_string())
    print(v[v.core].groupby(["area","factor_current"]).size())
    print(v[v.core].groupby(["area","tier"]).wrong.agg(["size","sum"]))


if __name__=="__main__":
    main()
