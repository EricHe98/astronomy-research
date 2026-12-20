"""Search published period tables around each pilot. Do not open linked light curves."""
import json
from census import get, save, pd, HERE, SOURCES, VIZ

CATS="II/366/catv2021,J/MNRAS/519/5271/table,J/ApJS/279/50/table3,J/ApJS/279/50/table4,J/ApJS/258/16"
TABLES=CATS.split(",")
TABLES[-1]+="/tess-ebs"


def search(a):
    params={"-source":CATS,"-c":f"{a.ra:.10f} {a.dec:.10f}","-c.rs":"6","-out.max":"unlimited"}
    raw=get(f"history_{a.source_id}.tsv",VIZ,params).decode("latin1")
    assert "#ERROR" not in raw and "truncated" not in raw.lower()
    parts=raw.split("#Table\t")[1:]
    found=set()
    for part in parts:
        nm=part.split("#Name: ")[1].splitlines()[0].strip()
        found.add(nm)
        r=[l for l in part.splitlines()[1:] if l and not l.startswith("#")]
        k=dict(ogle=a.ogle,source_id=a.source_id,catalogue=nm)
        if not r:
            yield dict(**k,entries=0)
            continue
        assert len(r)>=4 and r[2].startswith("-")
        for line in r[3:]:
            values=dict(zip(r[0].split("\t"),[v.strip() for v in line.split("\t")],strict=True))
            yield dict(**k,entries=len(r)-3,record=json.dumps(values,sort_keys=True))
    assert found==set(TABLES),found


def main():
    x=pd.read_csv(HERE/"pilot.csv",dtype={"source_id":str})
    rows=[]
    for a in x.itertuples():
        h=list(search(a))
        print(a.ogle,[t["catalogue"] for t in h if t["entries"]],flush=True)
        rows.extend(h)
    save(pd.DataFrame(rows),"pilot_history")
    save(pd.DataFrame(SOURCES),"history_sources")


if __name__=="__main__":
    main()
