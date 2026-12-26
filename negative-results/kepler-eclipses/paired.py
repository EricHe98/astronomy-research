"""Paired observables. No sign sorting or replacement of missing stars."""
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from basics import C,HERE,read,sample,save,centered,QUAD,mad
from fitting import fit
from optical import arrays


def series(k,filtername):
    if filtername in ("r","g","i"):
        z=pd.read_csv(C/f"optical-{k}.csv")
        return z[z.band==filtername].copy()
    z=pd.read_csv(C/f"{k}-neo-{filtername}.csv")
    z=z[z.reason=="keep"].copy()
    return z[z.groupby("season").t.transform("size")>=2]


def paired():
    p=sample().set_index("KIC")
    z=read("clocks").set_index("KIC")
    v=read("visible").set_index("KIC")
    ir=read("infrared").set_index("KIC")
    a=p[["group","other6","other12","RUWE","per","pdepth","sdepth"]].copy()
    a["optical"]=z.gate
    a["back"]=z.back
    a["gaia_clean"]=(a.other6<.1)&(a.other12<.5)&(a.RUWE<1.5)
    a["stable"]=a.gaia_clean&(abs(z.back)<=.10)
    for b in ("r","g","i"):
        y=v[v.band==b]
        for col in ("A","a4","a8","abin","jk","n","d1","d2","odd","cond"):
            a[b+"_"+col]=y[col]
    for b in ("w1","w2","old"):
        y=ir[(ir.band==("w2" if b=="w2" else "w1"))&(ir.kind==("old" if b=="old" else "neo"))]
        a[b+"_gate"]=y.gate
        for col in ("A","a4","a8","abin","jk","n","d1","d2","odd","cond"):
            a[b+"_"+col]=y[col]
        if b=="w1":
            for col in ("minus","plus","early","late","forward","reverse","overlap","tight","relaxed","thinned","thin_max"):
                a[col]=y[col]
    a["included"]=(a.optical=="pass")&(a.w1_gate=="pass")&(a.group!="field")
    a["change"]=a.r_A-a.w1_A
    a["cadence_error"]=a.thinned-a.r_A
    a["sum_r"]=a.r_d1+a.r_d2
    a["sum_w1"]=a.w1_d1+a.w1_d2
    a["paired_years"]=np.nan
    a["r_over"]=np.nan
    for k in a[a.included].index:
        r=series(k,"r")
        w=series(k,"w1")
        r=r[r.t.between(w.t.min(),w.t.max())]
        a.loc[k,"paired_years"]=r.season.nunique()
        if len(r)>=40 and r.season.nunique()>=3:
            q=fit(*arrays(r)[:4])[0]
            if q["cond"]<=7 and q["d1"]+q["d2"]>.10:
                a.loc[k,"r_over"]=q["A"]
    return a


def compare(d):
    return dict(n=len(d),median=d.median(),positive=int((d>0).sum()),spread=mad(d.to_numpy()) if len(d) else np.nan)


def checks(a):
    a=a[a.included].copy()
    diffs={"main":a.change,"clean":a.change.where(a.stable),"gaia":a.change.where(a.gaia_clean),
           "low_asymmetry":a.change.where(abs(a.r_odd)<.025),"stable_clock":a.change.where(abs(a.back)<=.10),
           "W2":(a.r_A-a.w2_A).where(a.w2_gate=="pass"),"AllWISE":(a.r_A-a.old_A).where((a.old_cond<5)&(a.old_n>=40)&(a.old_d1+a.old_d2>.1)),
           "concurrent":a.r_over-a.overlap,"thinned":a.thinned-a.w1_A,"cadence_bias":a.cadence_error,
           "visible_g_r":(a.g_A-a.r_A).where((a.g_n>100)&(a.g_cond<5)),
           "visible_r_i":(a.r_A-a.i_A).where((a.i_n>100)&(a.i_cond<5))}
    for key in ("a4","a8","abin"):
        diffs[key]=a["r_"+key]-a["w1_"+key]
    for key in ("minus","plus","relaxed","tight"):
        diffs[key]=a.r_A-a[key]
    for key,other in (("early","late"),("late","early"),("forward","reverse"),("reverse","forward")):
        diffs[key]=(a.r_A-a[key]).where(a[other].notna())
    high=a[a.group=="unequal"]
    low=a[a.group=="similar"]
    i,j=linear_sum_assignment(abs(high.sum_r.to_numpy()[:,None]-low.sum_r.to_numpy()[None,:]))
    subset=high.index[i].union(low.index[j])
    diffs["matched_depth"]=a.change.where(a.index.isin(subset))
    save(pd.DataFrame(dict(unequal=high.index[i],similar=low.index[j],sum_high=high.sum_r.to_numpy()[i],
        sum_low=low.sum_r.to_numpy()[j],paired_change=high.change.to_numpy()[i]-low.change.to_numpy()[j])),"matched_depth")
    records=[]
    for key,d in diffs.items():
        entry=dict(test=key)
        for name in ("unequal","similar","intermediate"):
            x=d[a.group==name].replace([np.inf,-np.inf],np.nan).dropna()
            entry.update({name+"_"+k:v for k,v in compare(x).items()})
        entry["difference"]=entry["unequal_median"]-entry["similar_median"]
        records.append(entry)
    t=pd.DataFrame(records)
    save(t,"challenges")
    save(pd.DataFrame(diffs).reset_index(),"case_tests")
    print(t[["test","unequal_n","unequal_median","similar_n","similar_median","difference"]].round(4).to_string(index=False))


def main():
    a=paired()
    save(a.reset_index(),"pairs")
    checks(a)


if __name__=="__main__":
    main()
