"""Check the full archive comparison with the compact day and footprint ledgers."""
import csv
from collections import Counter
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent


def ledger(file):
    with (HERE/file).open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f))


def verify():
    info=json.loads((HERE/"coverage.json").read_text())
    meta=info["inventory"]
    assert meta["original"]==2160 and len(meta["position_controls"])==8
    assert min(r["edge_arcsec"] for r in meta["position_controls"].values())>0
    sky=ledger("archive_edges.csv")
    assert len(sky)==sum(item["n"] for item in meta["counts"])
    assert Counter((v["archive"],v["access"],int(v["independent"])) for v in sky)=={
        (s["archive"],s["access"],int(s["independent"])):s["n"] for s in meta["counts"]}
    table=ledger("daily_caps.csv")
    start,end=map(int,info["interval_mjd"])
    assert len(table)==8*(end-start+1)
    assert set(info["objects"])==set(meta["position_controls"])
    for name,record in info["objects"].items():
        cap={int(r["day_mjd"]):float(r["cap_deg"]) for r in table if r["name"]==name}
        assert set(cap)==set(range(start,end+1))
        assert abs(max(cap.values())-record["max_extent_deg"])<1.e-6
        # A one-degree padding around every predicted cap fits in the query rectangle.
        assert max(cap.values())+1<7.9
        for observatory,detail in record["archives"].items():
            matches=[r for r in sky if r["archive"]==observatory]
            if not matches:
                assert detail is None
                continue
            assert len(matches)==detail["n"]
            bounds=[]
            for r in matches:
                days=range(int(r["start_day"]),int(r["last_day"])+1)
                bounds.append((float(r["lower_edge_deg"])-max(cap[t] for t in days),r["dataset"]))
            assert min(bounds)[0]>0 and detail["possible"]==[]
            assert abs(min(bounds)[0]-detail["min_clearance_deg"])<1.e-6
    print(len(info["objects"]),"tracks,",sum(t["accepted"] for t in info["objects"].values()),
          "accepted grid points,",len(sky),"archive rows,",len(table),"daily caps, zero intersections")


if __name__=="__main__":
    verify()
