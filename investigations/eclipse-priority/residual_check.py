"""Post-outcome sensitivity using measured residual scatter as a noise floor."""
import numpy as np
from policy import ordered,payout
from epochs import read


def main():
    a=read("verdicts")
    for name,q in a[a.core].sort_values("source_id").groupby("area"):
        noise=np.maximum(q.later_residual,q.corrected_error)
        v=q[q.later_rms>=2*noise]
        results=payout(ordered(v,v.later,v.instability),np.ones(len(v),int),v.wrong.to_numpy(bool),[25])
        print(name,"residual above formal",q.later_residual.gt(q.corrected_error).sum(),
              "of",len(q),"medians",q.later_residual.median(),q.corrected_error.median())
        print({k:int(b[0]) for k,b in results.items()})


if __name__=="__main__":
    main()
