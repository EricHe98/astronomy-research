"""Offline cross-check of the published tables with Python's standard library."""
import csv
from collections import Counter
from math import isclose
from pathlib import Path
from statistics import mean,median

ROOT=Path(__file__).resolve().parent
SID=1.00273790935
STAR="OGLE-SMC-ECL-07689"


def read(name):
    with (ROOT/(name+".csv")).open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f))


def filtered(name,**values):
    return [r for r in read(name) if all(r[k]==str(v) for k,v in values.items())]


def frequency():
    parents=read("coverage4")
    assert len(parents)==67971 and len({r["ogle"] for r in parents})==67971
    assert Counter(r["reason"] for r in parents)==dict(outside=41114,match=26837,crowded=18,cataclysmic=2)
    t=read("clocks")
    assert {r["source_id"] for r in t}=={r["dr4"] for r in parents if r["reason"]=="match"}
    assert Counter(r["group"] for r in t)==dict(new=22232,rapid=4215,roman=390)
    diffs=[]
    count=Counter()
    targets=set()
    for r in t:
        a,b=float(r["period4"]),float(r["current"])
        free=all(abs(a/b/k-1)>.01+1.e-12 for k in (.5,1,2))
        assert free==(float(r["factor"])==0)
        u,v=2/a,2/b
        pair=abs(u-v),u+v
        if free and r["group"]=="new":
            diffs.append(pair)
        hit=free and min(abs(x-SID) for x in pair)<=.0002
        assert hit==(r["flag"]=="True")
        if hit:
            count[r["group"]]+=1
            targets.add(r["ogle"])
    assert len(diffs)==2679 and count==dict(new=6,rapid=7)
    q=filtered("windows",group="new",area="both")
    comp=[]
    for r in q:
        f=SID+float(r["offset"])
        n=sum(abs(x-f)<=.0002 or abs(y-f)<=.0002 for x,y in diffs)
        assert n==int(r["hits"])
        if float(r["offset"]):
            comp.append(n)
    assert len(comp)==200 and mean(comp)==.5 and max(comp)==3
    assert targets=={r["ogle"] for r in read("physical")}
    assert all(int(r["flags"])==0 for r in read("sky_offsets") if float(r["distance"]))
    print("PASS 67,971 candidates, 26,837 links, 6 reserved and 7 pilot conflicts, 200 comparisons")


def sectors():
    raw=[]
    for tag,n in [("control",80),("remaining",478),("pilot",36)]:
        requests=read("tess_"+tag)
        z=read("sectors_"+tag)
        assert len(z)==len(requests)==n
        counts={(r["source_id"],r["sector"]):int(r["rows"]) for r in requests}
        for r in z:
            assert int(r["raw"])==counts[r["source_id"],r["sector"]]
            assert int(r["raw"])==sum(int(r[k]) for k in ("flags","target","sky","kept"))
        raw.extend(counts)
    assert len(raw)==len(set(raw))==594
    assert [int(r["correct"]) for r in read("control_decision")]==[8,7]
    assert not any(r["numerical_pass"]=="True" for r in read("rules_pilot"))
    for batch,totals in [("control",[7,7]),("remaining",[9,10]),("combined",[10,10])]:
        x=filtered("hardware_controls",batch=batch,mask="full_on")
        assert [int(r["correct"]) for r in x]==totals
        assert all(int(r["false_wins"])==0 for r in x)
    for r in filtered("hardware_rules",batch="pilot",mask="full_on",sample="all",trial="A"):
        q=filtered("detectors",batch="pilot",ogle=r["ogle"],full_on=True)
        assert int(r["usable"])==len(q)
        values=[float(t["A_amplitude"])-float(t["B_amplitude"]) for t in q]
        assert isclose(median(values),float(r["delta"]),abs_tol=1e-10)
        if r["role"]=="pilot":
            assert min(values)>0 and r["passes"]=="True"
            v=filtered("field_results",ogle=r["ogle"],target=True,trial="A")
            assert len(v)==1 and int(v[0]["strongest_amp"])==len(q)
        else:
            assert r["passes"]=="False"
    assert [int(r["n"]) for r in filtered("australia_results",passes=True)]==[29,53]
    print("PASS 594 sector records, original control failure, additional recoveries and SkyMapper")


def seasons():
    assert len(read("season_roster"))==65
    assert len(filtered("season_roster",role="control"))==52
    for name,correct,hits in [("season",[50,37],4),("clean",[38,37],3)]:
        c=filtered(name+"_controls",paired="all")
        assert [int(r["correct"]) for r in c]==correct and all(int(r["incorrect"])==0 for r in c)
        assert sum(r["role"]!="control" and r["supports_ground_alias"]=="True"
                   for r in read(name+"_decision"))==hits
        assert filtered(name+"_decision",ogle=STAR)[0]["supports_ground_alias"]=="True"
    for band,n,better in [("G",6,5),("I",13,11)]:
        rows=filtered("season_errors",ogle=STAR,band=band)
        assert len(rows)==n and all(r["refit"]=="gaia" for r in rows)
        assert sum(float(r["gaia_one"])<float(r["ogle_one"]) for r in rows)==better
        scores=filtered("season_scores",ogle=STAR,band=band)[0]
        for k in ("flat","gaia_one","gaia_half","ogle_one","ogle_half"):
            assert isclose(mean(float(r[k]) for r in rows),float(scores[k]),abs_tol=1.e-10)
    a=filtered("physical",ogle=STAR)[0]
    ratio=(float(a["current"])/float(a["period4"]))**(2/3)
    assert 40<ratio<40.2 and isclose(ratio,float(a["scale_B_over_A"]))
    assert len(filtered("smc_transits",clean=True))==62
    z=read("nsc_decision")
    assert len(z)==65 and all(r["support"]=="none" for r in z)
    assert sum(r["role"]=="control" and r["trusted"]=="A" for r in z)==2
    assert sum(int(r["returned"]) for r in read("nsc_delivered"))==7563
    print("PASS 65 season tests, 19 family refits, conditional size ratio and failed external comparison")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Re-run without -O")
    frequency()
    sectors()
    seasons()
