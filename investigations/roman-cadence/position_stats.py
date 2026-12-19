"""A reusable two-date position list, with selection totals grouped at detector level."""
from windows import read,save,pd,np


def list_positions():
    p=read("positions")
    c=read("position_credit")
    t=read("targets")[["id","ra","dec","I","V","p","e","amp","p2"]]
    q=p.merge(t,on="id",validate="one_to_one")
    q=q.merge(c[["id","Cao_consistent","other_consistent","any_spatial","any_consistent"]],
              on="id",validate="one_to_one")
    q=q[q.repeat].copy()
    q["period_h"]=q.p*24
    q["period_err_s"]=q.e*86400
    cols=["id","kind","I","V","period_h","period_err_s","amp","ra","dec","comparison",
          "lost_repeat","late_nominal","late_nominal_score","within_original_radius","changed_detector",
          "Cao_consistent","other_consistent","any_spatial","any_consistent","matched_both","offset"]
    for date in ["late","early"]:
        d=pd.concat([read(k+"_"+date) for k in ["stars","neighbours"]],ignore_index=True)
        d=d[d.row.notna()][["id","row","flux","primary_err","second_err"]]
        d[date+"_AB"]=31.4-2.5*np.log10(d.flux)
        d=d.rename(columns={"row":date+"_best_row","primary_err":date+"_primary_err",
                            "second_err":date+"_second_err"}).drop(columns="flux")
        q=q.merge(d,on=["id",date+"_best_row"],how="left",validate="one_to_one")
        assert q[date+"_AB"].notna().all()
        cols.extend(date+"_"+k for k in ["det","best_row","ra","dec","sep","n","AB","primary",
                                         "primary_err","score","runner","second","second_err","secondary_score"])
    assert len(q)==117 and q.lost_repeat.sum()==23
    save(q[cols].sort_values(["lost_repeat","id"],ascending=[False,True]),"selected_positions")
    print(q[q.lost_repeat][["period_h","I","late_AB","late_primary","late_primary_err","late_sep","offset"]].describe().round(5).to_string())


def detector_ranges():
    p=read("positions").query("both_dates").copy()
    q=p.merge(read("position_credit")[["id","any_consistent"]],on="id",validate="one_to_one")
    rows=[]
    for sample,v in [("all",q),("reserved",q[q.comparison=="reserved_detectors"]),
                     ("development",q[q.comparison=="development"]),("new_chip",q[q.changed_detector])]:
        sets=[("none",0,v)]
        for date in ["late","early"]:
            key=date+"_det"
            for det in sorted(v[key].unique()):
                sets.append((date,det,v[v[key]!=det]))
        for visit,det,z in sets:
            r=z[z.repeat]
            t=r[r.lost_repeat]
            rows.append(dict(sample=sample,omit=visit,detector=det,parent=len(z),repeated=len(r),missed=len(t),
                     fraction_repeat=len(t)/len(r),fraction_parent=len(t)/len(z),
                     no_clean=t.late_nominal.eq("no_clean_match").sum(),inside=t.within_original_radius.sum(),
                     earlier_agree=t.any_consistent.sum()))
    results=pd.DataFrame(rows)
    save(results,"detector_omissions")
    print(results.groupby(["sample","omit"]).fraction_repeat.agg(["min","max"]).round(4))


def controls():
    m=read("mispaired")
    p=read("positions")
    d=m.merge(p[["id","late_best_row","repeat","lost_repeat"]],on="id",suffixes=("","_original"),
              validate="many_to_one")
    rows=[]
    for label,q in [("all",d),("new_chip",d[d.changed]),("original_loss",d[d.lost_repeat])]:
        for tag,z in [("all",q),("resolved",q[q.resolved]),("overlap",q[~q.resolved])]:
            t=z[z.repeat]
            rows.append(dict(sample=label,separation=tag,assignments=len(z),stars=z.id.nunique(),
                 repeated=len(t),repeat_stars=t.id.nunique(),also_original=t.repeat_original.sum(),
                 same_position=(t.late_best_row==t.late_best_row_original).sum(),
                 max_primary_cycles=t.late_cycles.max(),max_nearest_cycles=t.late_nearest.max()))
    z=pd.DataFrame(rows)
    save(z,"mispaired_summary")
    print(z.round(4).to_string(index=False))


if __name__=="__main__":
    list_positions()
    detector_ranges()
    controls()
