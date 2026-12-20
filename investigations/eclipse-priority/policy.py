"""Equal-cost policies for an ID-sorted list of stars. No learned weights."""
import numpy as np

BUDGETS=(10,25,50,75)
METHODS=("rank","stability","later","catalogue","combined")
CONTRASTS=(("later","rank"),("later","stability"),("stability","rank"),
           ("later","catalogue"),("catalogue","rank"),("combined","rank"))


def groups(df):
    ix=np.floor(df.ra.to_numpy()/2).astype(int)
    iy=np.floor(df.dec.to_numpy()/2).astype(int)
    return np.unique(np.stack((ix,iy),axis=1),axis=0,return_inverse=True)[1].ravel()


def ordered(df,b,instability):
    """Return one or more orderings in the same column order as the input."""
    ids=df.source_id.to_numpy().astype(np.int64)
    assert np.all(np.diff(ids)>0)
    rank=df.global_ranking.to_numpy()
    tier=df.tier.to_numpy()
    assert np.isfinite(rank).all() and np.isin(tier,[0,1,2]).all()
    slope=np.atleast_2d(b)
    change=np.atleast_2d(instability)
    assert slope.shape==change.shape and slope.shape[1]==len(rank)
    bucket=np.floor(50*rank+1e-11)
    return {
        "rank":np.argsort(rank,kind="stable")[None,:],
        "catalogue":np.lexsort((rank,tier))[None,:],
        "later":np.argsort(slope,axis=1,kind="stable"),
        "stability":np.argsort(-change,axis=1,kind="stable"),
        "combined":np.lexsort((-change,np.broadcast_to(bucket,slope.shape)),axis=1),
    }


def keep_slots(base,order,measured):
    """Unmeasured stars remain at their original rank slots, even across the cutoff."""
    q=base.copy()
    q[measured[base]]=order[measured[order]]
    return q


def payout(orders,w,wrong,budgets=BUDGETS):
    """Count the first floor(cost * N) checks, including repeated spatial groups."""
    w=np.atleast_2d(w)
    assert w.shape[1]==len(wrong) and np.min(w)>=0
    n=w.sum(axis=1)
    total=w @ wrong.astype(np.int64)
    output={"n":n,"disputes":total}
    for method,order in orders.items():
        counts=np.take_along_axis(w,order,axis=1)
        through=np.cumsum(counts,axis=1)
        bad=wrong[order]
        running=np.cumsum(counts*bad,axis=1)
        for cost in budgets:
            slots=(n*cost)//100
            # Index of the last checked star. A draw can stop inside repeated copies.
            last=(through<slots[:,None]).sum(axis=1)
            rows=np.arange(len(w))
            delta=through[rows,last]-slots
            result=running[rows,last]-delta*np.broadcast_to(bad,w.shape)[rows,last]
            assert (result>=0).all() and (result<=np.minimum(total,slots)).all()
            output[f"slots_{cost}"]=slots
            output[f"{method}_{cost}"]=result
    return output


def proportion(x,n):
    return np.divide(x,n,where=n>0,out=np.full(len(n),np.nan))


def measures(record,budget):
    slots=record[f"slots_{budget}"]
    bad=record["disputes"]
    n=record["n"]
    out={"yield_random":proportion(bad,n),"recall_random":proportion(slots,n)}
    for k in METHODS:
        caught=record[f"{k}_{budget}"]
        out["yield_"+k]=proportion(caught,slots)
        out["recall_"+k]=proportion(caught,bad)
    for a,b in CONTRASTS:
        out[a+"_vs_"+b]=out["yield_"+a]-out["yield_"+b]
    return out
