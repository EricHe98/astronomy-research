"""Post-hoc support for a like-with-like comparison. No new classification rule."""
from scipy.optimize import linear_sum_assignment
from catalogues import np,pd,read,save


def cohort():
    a=read("processing")
    a["area"]="inside"
    b=read("outer_result").query("well_sampled").copy()
    b["area"]=np.where(b.independent,"outside","other")
    z=pd.concat([a,b],ignore_index=True).sort_values("source_id")
    assert not z.source_id.duplicated().any()
    return z[z.unmatched|z.known]


def match(z,variant):
    # Never use a release difference or the later catalogue for this assignment.
    # Equal weights within fixed calipers. The dummy penalty exceeds the largest
    # total cost, so assignment first maximises cardinality, then minimises cost.
    c=z[z.known].copy()
    if variant=="short":
        c=c[c.test_box]
    q=z[z.unmatched].copy()
    a=c.reset_index(drop=True)
    b=q.reset_index(drop=True)
    def diff(col,log=False):
        u=a[col].to_numpy()[:,None]
        v=b[col].to_numpy()[None,:]
        return abs(np.log2(u/v)) if log else abs(u-v)
    scores=[diff("global_ranking")/.02,diff("phot_g_mean_mag")/.5,diff("width",True)]
    if variant!="no_period":
        scores.append(diff("period",True))
    valid=np.max(scores,axis=0)<=1.
    cost=np.sum(np.square(scores),axis=0)
    dummy=10.*len(a)
    assignments=np.column_stack([np.where(valid,cost,2*dummy),np.full((len(a),len(a)),dummy)])
    rows=[]
    for i,j in zip(*linear_sum_assignment(assignments)):
        k=a.iloc[i]
        record=dict(variant=variant,control=k.source_id,options=int(valid[i].sum()),
                    control_area=k.area,control_ratio=k.ratio,control_delta=k.coefficient_change,
                    control_G=k.phot_g_mean_mag,control_rank=k.global_ranking,control_P=k.period,
                    control_width=k.width,match=j<len(b))
        if j<len(b):
            assert valid[i,j]
            m=b.iloc[j]
            record.update(candidate=m.source_id,candidate_area=m.area,candidate_ratio=m.ratio,
                          candidate_delta=m.coefficient_change,candidate_G=m.phot_g_mean_mag,
                          candidate_rank=m.global_ranking,candidate_P=m.period,candidate_width=m.width,
                          cost=cost[i,j],difference=m.coefficient_change-k.coefficient_change)
        rows.append(record)
    w=pd.DataFrame(rows)
    assert not w.candidate.dropna().duplicated().any()
    return w


def main():
    z=cohort()
    r=pd.concat([match(z,k) for k in ["all","short","no_period"]],ignore_index=True)
    save(r,"matched_checks")
    for label,p in r.groupby("variant"):
        u=p[p.match]
        print(label,len(u),"of",len(p),"candidate lower",u.difference.lt(0).sum())
        print(u[["candidate_ratio","control_ratio","difference","control_G","candidate_G",
                 "candidate_rank","control_rank","candidate_P","control_P"]].median().round(4).to_dict())
    s=z[z.known & z.test_box]
    assert len(s)==12
    save(s[["source_id","binary_name","area","period","global_ranking","width","phot_g_mean_mag",
            "shared","coefficient3","coefficient4","coefficient_new","ratio"]],"short_binaries")


if __name__=="__main__":
    main()
