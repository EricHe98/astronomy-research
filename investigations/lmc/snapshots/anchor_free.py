"""Post-test objection. Difference the two held-out comparisons to remove their shared anchor."""
import json
import pandas as pd
import numpy as np

from census import HERE
from november import write
from october import score,uncertainty


def contrast(t,arm):
    g=t[(t.arm==arm)&(t.group=="primary")&(t.status=="usable")]
    a,b=[g[g.date==date].set_index("ogle") for date in ["2026-11-09","2026-11-10"]]
    common=a.index.intersection(b.index)
    a,b=a.loc[common],b.loc[common]
    assert (a.det18==b.det18).all() and np.allclose(a.m18,b.m18)
    r=pd.DataFrame(dict(det18=a.det24,det24=b.det24,shared=a.det18,
                        omit=a.omit,in_reduction=a.in_reduction,
                        delta=b.mnew-a.mnew,offset=b.offset-a.offset,
                        prediction=b.prediction-a.prediction,shifted=b.shifted-a.shifted))
    assert np.allclose(r.delta,b.delta-a.delta)
    # This retains the reference subsets selected by the original matching.
    # Use the raw contrast as well, which contains no anchor photometry.
    v=dict(score=score(r),unadjusted=score(r,False),
           outside=score(r[~r.in_reduction]),adjustment_rms=float(np.sqrt((r.offset**2).mean())))
    for key in ["det18","det24","shared","omit"]:
        v[key]=uncertainty(r,key)
    r=r.rename(columns={"det18":"det09","det24":"det10","shared":"det_oct18"})
    return r.reset_index().assign(arm=arm),v


if __name__=="__main__":
    t=pd.read_csv(HERE/"reserve_ledger.csv")
    tables=[]
    result={}
    for arm in ["broad","locked"]:
        tab,v=contrast(t,arm)
        tables.append(tab)
        result[arm]=v
        print(arm,v["score"])
        print("unadjusted, outside gains",v["unadjusted"]["gain"],v["outside"]["gain"])
        print("blocked by 9th, 10th",*[np.array(v[k]["ci"])[:,2] for k in ["det18","det24"]])
    write(pd.concat(tables,ignore_index=True),"anchor_free.csv")
    (HERE/"anchor_free.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
