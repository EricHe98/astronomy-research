"""Re-allocate controls before selecting the photometric calibration stars."""
from pathlib import Path
import argparse
import lightcurves as lc
from inputs import np,pd,save,read,CACHE,HERE
from acquire import frames,full_targets,historical
from evaluate import compare
from replay import differences
from score import programme,summarize


def reduce(visit):
    xc = full_targets(visit)
    obs = frames(visit)
    known = lc.listed()
    folder = CACHE/"comparison_first"
    folder.mkdir(exist_ok=True,parents=True)
    for det,g in xc.groupby("det"):
        lc.extract(visit,det,obs[obs.det==det].sort_values("step"),g,known,
                   control_first=True,folder=folder)
        print("alternate",visit,det,len(g),flush=True)
    for old in [False,True]:
        x = historical(visit)
        if old:
            work = []
            for label in ["primary","half"]:
                part = x[x["old_"+label]].copy()
                part["centre"] = part["old_"+label+"_hjd"]
                part["phase"],part["optical_depth"] = label,part.depth1
                work.append(part)
            tasks = pd.concat(work)
        else:
            tasks = programme(visit)
        output = []
        for a in tasks.itertuples():
            with np.load(folder/(visit+"-"+a.ogle+".npz")) as f:
                z = dict(f)
            result,_ = summarize(a,z)
            output.append(result)
        current = pd.DataFrame(output)
        name = ("older_" if old else "")+"direct_"+visit
        prior = pd.read_csv(HERE/(name+".csv"))
        t = current.merge(prior[["ogle","phase","position","hit","status","n_controls","sd_hit"]],
                          on=["ogle","phase"],suffixes=("","_original"),validate="one_to_one")
        assert len(t)==len(current)==len(prior)
        assert t.position.fillna(-1).eq(t.position_original.fillna(-1)).all()
        save(t,"swap_"+name)


def stats(visit):
    x = pd.read_csv(HERE/("swap_direct_"+visit+".csv"))
    t = historical(visit)
    old = pd.read_csv(HERE/("swap_older_direct_"+visit+".csv"))
    primary = x.phase.eq("primary")
    quarter = x.phase.isin(["minus","plus"])
    shape = pd.read_csv(HERE/"historical.csv").query("survey=='IV' and phase=='primary'").set_index("ogle")
    z = x.ogle.map(shape["drop"])
    results = []
    s = t[["ogle","P","old_P","det","reason"]].copy()
    for k,table in [("old",old),("new",x)]:
        q = table[table.phase.isin(["primary","half"])].set_index("ogle")
        assert q.index.is_unique
        for field in ["hit","sd_hit","phase","reverse_hit"]:
            s[k+"_"+field] = s.ogle.map(q[field])
    for method in ["hit","sd_hit","reverse_hit"]:
        for label,a,b in [("primary",primary,quarter),("shape",primary & z.ge(.05),primary & z.lt(.05))]:
            results.append(dict(visit=visit,test=label,**compare(x,a,b,method)))
        for mode in ["primary","either"]:
            r = differences(s,mode,method,"all",visit)
            results.append(dict(visit=visit,test="historical_"+mode,rule=method,n=r["new_n"],m=r["old_n"],
                         hits=r["new_hits"],other_hits=r["old_hits"],rate=r["new_rate"],other=r["old_rate"],
                         gain=r["change"],low=r["new_low"],high=r["new_high"],other_low=r["old_low"],
                         other_high=r["old_high"],gain_low=r["change_low"],gain_high=r["change_high"],
                         draws=r["draws"]))
    out = pd.DataFrame(results)
    save(out,"swap_tests_"+visit)
    print(out[out.rule.eq("hit")][["visit","test","hits","n","other_hits","m","gain","gain_low","gain_high"]].round(3))
    print(pd.crosstab(x.loc[primary,"status_original"],x.loc[primary,"status"]))


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("visit",choices=["early","late"])
    args = p.parse_args()
    reduce(args.visit)
    stats(args.visit)
