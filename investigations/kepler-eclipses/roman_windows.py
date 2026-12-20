"""Check every predicted Roman exposure against the optical clock. No pixel access."""
import numpy as np
import pandas as pd
from basics import read,save,C,centered,QUAD

def main():
    s=pd.read_csv(C/"predicted.csv")
    k=read("clocks")
    rows=[]
    for star in read("metadata").KIC:
        info=k[k.KIC==star].iloc[0]
        for band,x in s[s.KIC==star].groupby("optical_element"):
            entry=dict(KIC=star,filter=band,exposures=len(x),blocks=x.block.nunique(),clock=info.gate)
            rows.append(entry)
            if not np.isfinite(info.p):
                entry["status"]="no_clock"
                continue
            p=((x.bjd-info.anchor)/info.p)%1
            # Propagated empirical allowance, including a conservative 10 s for the Earth/L2 difference.
            tol=max(.002,info.phase_max if np.isfinite(info.phase_max) else .05)+10/86400/info.p
            entry["margin"]=tol
            for q,label in zip(QUAD,["one","two","up","down"]):
                d=abs(centered(p-q))
                entry[label]=x[d<=.05].block.nunique()
                entry[label+"_safe"]=x[d+tol<=.05].block.nunique()
                entry[label+"_closest"]=d.min()
            ok=entry["one"]>=2 and entry["two"]>=2 and entry["up"]>=1 and entry["down"]>=1
            safe=entry["one_safe"]>=2 and entry["two_safe"]>=2 and entry["up_safe"]>=1 and entry["down_safe"]>=1
            entry["status"]="clock" if info.gate!="pass" else ("controls_needed" if safe else ("timing" if ok else "coverage"))
    t=pd.DataFrame(rows)
    save(t,"roman_windows")
    print(t.groupby(["KIC","status"]).size())
    print(t[t.status=="controls_needed"].to_string(index=False))


if __name__=="__main__":
    main()
