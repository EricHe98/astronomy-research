"""Adverse controls for the primary-position diagnostic. Keep the field and change the periods."""
from hashlib import sha256
from align import ARC,path
from scan import process,frequencies,population
from matching import choose
from windows import C,save,read,unit,pd,np,cKDTree
from previous import source,PARTS
from other import hf
from neighbours import near,table


def eligibility():
    q=read("targets")
    keys=("08358","08156","08808","08872","08847","08375")
    z=q[q.id.str.endswith(keys)]
    sql="SELECT source_id,ra,dec,phot_g_mean_mag,phot_g_n_obs,phot_g_mean_flux_over_error,phot_variable_best_class FROM gaiadr4.gaia_source WHERE "+near(z,"",1.5)
    g=table("gaia-eligibility",sql)
    rows=[]
    for a in z.itertuples():
        sep=np.linalg.norm(unit(g.ra,g.dec)-unit(a.ra,a.dec),axis=1)*ARC
        t=g[sep<=1.5].copy()
        if t.empty:
            rows.append(dict(id=a.id,found=False))
        else:
            t["sep"]=sep[sep<=1.5]
            rows.extend(dict(id=a.id,found=True,**r) for r in t.to_dict("records"))
    save(pd.DataFrame(rows).sort_values(["id","sep","source_id"]),"gaia_eligibility")


def external():
    """Both public tables cover the long visit. Include all 2-arcsec neighbours and named matches."""
    p=read("positions").merge(read("targets")[["id","ra","dec","p"]],on="id",validate="one_to_one")
    c=pd.concat([pd.read_csv(source(f"periodic_{k}.csv")) for k in PARTS],ignore_index=True)
    b=pd.read_parquet(hf("data/variables.parquet"))
    c=c.rename(columns={"P_h":"period_h","id":"source"})
    b=b.rename(columns={"source_id":"source"})
    b["period_h"]=24*b.ls_peak_period_d
    rows=[]
    for name,cat in [("Cao",c),("vishnu597",b)]:
        tree=cKDTree(unit(cat.ra,cat.dec))
        for a in p.itertuples():
            xy=unit(a.ra,a.dec)
            ii=set(tree.query_ball_point(xy,2/ARC))
            if name=="Cao":
                ii.update(np.flatnonzero(c.known.fillna("").str.contains(a.id,regex=False)))
            if a.repeat:
                for visit in ("late","early"):
                    m=unit(getattr(a,visit+"_ra"),getattr(a,visit+"_dec"))
                    ii.update(tree.query_ball_point(m,.10/ARC))
            for j in sorted(ii):
                star=cat.iloc[j]
                sky=unit(star.ra,star.dec)
                offset=lambda x,y:np.linalg.norm(sky-unit(x,y))*ARC
                long=offset(a.late_ra,a.late_dec)
                short=offset(a.early_ra,a.early_dec)
                frac=abs(star.period_h/(24*a.p)-1)
                spatial=a.repeat and max(long,short)<=.10
                rows.append(dict(id=a.id,release=name,source=star.source,ra=star.ra,dec=star.dec,
                    hours=star.period_h,catalogue_hours=24*a.p,period_difference=frac,
                    named=a.id in str(star.get("known","")),flags=star.get("fl",""),
                    optical=offset(a.ra,a.dec),late=long,early=short,repeat=a.repeat,
                    spatial=spatial,consistent=spatial and frac<=.01))
    previous=pd.DataFrame(rows)
    save(previous.sort_values(["id","release","optical"]),"position_prior")
    for release,sel in (("Cao",previous.release.eq("Cao")),("other",previous.release.ne("Cao")),
                        ("any",np.ones(len(previous),bool))):
        for field in ("spatial","consistent"):
            p[release+"_"+field]=p.id.isin(previous.loc[sel&previous[field],"id"])
    save(p[["id","repeat","lost_repeat","changed_detector","comparison"]+
           [k+"_"+v for k in ("Cao","other","any") for v in ("spatial","consistent")]],"position_credit")
    print("earlier work",p.query("repeat").groupby("lost_repeat")[["Cao_consistent",
          "other_consistent","any_consistent","any_spatial"]].sum().to_string(),flush=True)


def challenge(star,other,shift):
    f,g=frequencies(other)
    true,second=frequencies(star)
    probe=star._replace(f0=f,freq=g,expected=g)
    row=dict(id=star.id,donor=other.id,shift=shift,true=true,second=second,f=f,g=g,
             changed=star.early_det!=star.late_det)
    needed=["n","hours","comparisons","primary_score","primary","status","row","flux0",
            "role","sep","second","second_err","second_score","max_daily","screen"]
    folder=C/"mispaired"
    folder.mkdir(exist_ok=True)
    for visit in ["early","late"]:
        with np.load(path(star.id,visit)) as z:
            sample=dict(z)
        near_rows,controls=process(probe,visit,sample)
        df=pd.DataFrame(near_rows+controls)
        for col in needed:
            if col not in df:
                df[col]=np.nan
        buf=df.to_csv(index=False,float_format="%.12g",lineterminator="\n").encode()
        file=f"{star.id[-5:]}-{shift}-{visit}.csv"
        (folder/file).write_bytes(buf)
        # Preserve unrounded results for ranking. The raw ledger digest uses 12 digits.
        result=choose(df[df.role!="control"],df[df.role=="control"],visit)
        result.pop("id")
        row.update({visit+"_"+k:v for k,v in result.items()})
        span=np.ptp(sample["time"][sample["inside"]])
        row[visit+"_dt"]=span
        row[visit+"_cycles"]=span*abs(f-true)
        row[visit+"_nearest"]=span*min(abs(f-v) for v in (true,2*true,3*true,second))
        row[visit+"_nrows"]=len(df)
        row[visit+"_sha256"]=sha256(buf).hexdigest()
    row["offset"]=np.nan
    if row["early_clear"] and row["late_clear"]:
        p=[unit(row[v+"_ra"],row[v+"_dec"]) for v in ("early","late")]
        row["offset"]=ARC*np.linalg.norm(p[0]-p[1])
    row["repeat"]=row["offset"]<=.10
    row["resolved"]=row["late_nearest"]>1
    return row


def run():
    eligibility()
    external()
    stars=[s for s in population().itertuples() if s.early and s.late and np.isfinite(frequencies(s)).all()]
    assert len(stars)>100 and [s.id for s in stars]==sorted(s.id for s in stars)
    rows=[]
    n=len(stars)
    for j,star in enumerate(stars):
        for shift in [n//3,(2*n)//3]:
            rows.append(challenge(star,stars[(j+shift)%n],shift))
        if j%25==0:
            print("rearranged",j+1,"of",n,flush=True)
    v=pd.DataFrame(rows)
    save(v,"mispaired")
    print(v.groupby(["shift","resolved","changed"]).repeat.agg(["sum","size"]).to_string())
    print(v[v.repeat][["id","donor","early_score","late_score","late_cycles","late_nearest","offset"]].round(4).to_string(index=False))


if __name__=="__main__":
    run()
