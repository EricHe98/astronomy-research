"""Offline re-count from the released tables with the Python standard library.

Use --star OGLE-LMC-ECL-04155 or --star 4661653908467938816 to look up a star.
Use --list to emit a compact CSV, one row per positional eclipse match.
"""
import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

ROOT=Path(__file__).resolve().parent


def rows(name):
    with (ROOT/(name+".csv")).open(encoding="utf-8",newline="") as f:
        yield from csv.DictReader(f)


def compatible(a,b):
    if not (a and b):
        return "missing"
    ratio=float(a)/float(b)
    if .99<=ratio<=1.01:
        return "direct"
    if .495<=ratio<=.505:
        return "half"
    if 1.98<=ratio<=2.02:
        return "double"
    return "disputed"


def status(r):
    link=compatible(r["p3"],r["period4"])
    return {"missing":"no comparison","disputed":"check both"}.get(link,"compatible")


def hrs(s):
    return f"{float(s)*24:.7f}" if s else ""


def view(r):
    return dict(ogle=r["ogle"],gaia_dr3=r["source_id"],gaia_dr4=r["dr4"],area=r["area"],
                ra_deg=r["ra"],dec_deg=r["dec"],group=r["reference"],release_check=status(r),
                dr3_hours=hrs(r["p3"]),dr4_hours=hrs(r["period4"]),ogle_hours=hrs(r["current"]),
                dr3_vs_ogle=compatible(r["p3"],r["current"]),
                dr4_vs_ogle=compatible(r["period4"],r["current"]),
                period2016_hours=hrs(r["period2016"]),pre_gaia_hours=hrs(r["period_iii"]))


def audit(all_rows):
    e=[r for r in all_rows if r["eclipse"]=="True"]
    assert (len(all_rows),len(e))==(5547,5421)
    assert len(set(r["source_id"] for r in all_rows))==5547
    assert not any(r["seen"]=="True" for r in e)
    assert sum(int(r["n3"]) for r in all_rows)==264260
    assert sum(int(r["n4"]) for r in all_rows)==455606
    assert sum(int(r["pairs"]) for r in all_rows)==223575
    assert sum(int(r["later_used"]) for r in all_rows)==219026
    counts=Counter()
    core={"lmc":[],"smc":[]}
    selected=set()
    for r in e:
        p3,g=r["p3"],r["current"]
        now=compatible(p3,g)=="disputed"
        state=status(r)
        assert state==["check both","no comparison","compatible"][int(r["tier"])]
        if state=="check both":
            assert r["kind"]=="NC"
            counts["all"]+=1
            counts["all_disputed"]+=now
            if r["in_literature"]=="False":
                counts["additional"]+=1
                counts["additional_bad"]+=now
            if r["legacy"]=="True" and r["period_iii"]:
                counts["early"]+=1
                counts["early_bad"]+=compatible(p3,r["period_iii"])=="disputed"
        p0=r["period2016"]
        steady=bool(p0 and .99<=float(g)/float(p0)<=1.01 and
                    (compatible(p3,p0)=="disputed")==now)
        assert steady==(r["stable_ref"]=="True")
        if not steady:
            continue
        counts[state]+=1
        counts[state+"_old"]+=now
        counts[state+"_new"]+=compatible(r["period4"],g)=="disputed"
        if state=="check both":
            selected.add(r["source_id"])
        if r["eligible"]=="True":
            core[r["area"]].append(r)
    assert [counts[k] for k in ("all","all_disputed","additional","additional_bad","early","early_bad")]==[
        964,956,186,183,532,531]
    for key,expected in {"check both":(701,697,168),"compatible":(1025,3,3),
                         "no comparison":(497,345,0)}.items():
        assert (counts[key],counts[key+"_old"],counts[key+"_new"])==expected
    for area,records in core.items():
        def ordering(r):
            return [float(r["global_ranking"]),-abs(1-float(r["ratio"])),float(r["later"]),
                    (int(r["tier"]),float(r["global_ranking"]))]
        hits=[]
        for j in range(4):
            ordered=sorted(records,key=lambda r:(ordering(r)[j],int(r["source_id"])))
            hits.append(sum(compatible(a["p3"],a["current"])=="disputed" for a in ordered[:len(records)//4]))
        assert hits=={"lmc":[179,203,296,298],"smc":[45,58,115,98]}[area]
    decisions=list(rows("decision"))
    assert len(decisions)==2 and all(r["failed"]=="no_empty_lists" and r["joint_pass"]=="False" for r in decisions)
    assert sum(1 for _ in rows("empty_draws"))==3
    votes=Counter()
    for r in rows("optical_scores"):
        if r["source_id"] in selected and r["release"]=="iii" and r["band"]=="I" and r["distinct"]=="True":
            a,b,c=[float(r[k]) for k in ("gaia_min","ogle_min","flat")]
            w="gaia" if a<min(b,c) else "ogle" if b<min(a,c) else "unresolved"
            assert w==r["winner"]
            votes[w]+=1
    assert votes=={"ogle":495,"gaia":1,"unresolved":5}
    print("PASS 5547 objects, 719866 Gaia records, clocks, ranks, failed test and 501 independent-era I series")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    group=p.add_mutually_exclusive_group()
    group.add_argument("--star")
    group.add_argument("--list",action="store_true")
    args=p.parse_args()
    s=list(rows("verdicts"))
    if args.star:
        hit=[r for r in s if args.star.upper() in [r["source_id"],r["dr4"],r["ogle"]]]
        if len(hit)!=1 or hit[0]["eclipse"]!="True":
            p.error("Use an unambiguous ID in the 5421-system eclipse list")
        for k,v in view(hit[0]).items():
            print(f"{k:22} {v or 'unavailable'}")
    elif args.list:
        a=[view(r) for r in s if r["eclipse"]=="True"]
        w=csv.DictWriter(sys.stdout,fieldnames=a[0].keys(),lineterminator="\n")
        w.writeheader()
        w.writerows(a)
    else:
        audit(s)


if __name__=="__main__":
    main()
