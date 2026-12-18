"""Freeze the complete two-date sample from the prior coverage and Gaia metadata."""
import argparse
import csv
from io import StringIO
import json
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE.parent / (name + ".json")).read_text(encoding="utf-8"))


def build():
    coverage = read("coverage")
    optical = {r["id"]:r for r in read("optical")["targets"]}
    rows = []
    for r in coverage["individuals"]:
        name = r["id"]
        e,l = r["epochs"]
        assert r["kind"]=="NC" and 17 <= r["I"] <= 20.5 and r["depth"] >= .35
        assert all(z["near_primary"] >= 6 and z["near_quadrature"] >= 10 for z in [e,l])
        assert [e["n"],l["n"]] == [216,579]
        assert all(len(z["detectors"])==1 for z in [e,l])
        gaia = sorted([x for x in optical[name]["close"] if x["r"]<=1.2],key=lambda x:x["r"])
        target = name[-5:]
        role = {"31706":"worked_example","12694":"prior_control"}.get(target,"prospective")
        rows.append(dict(ogle=name,role=role,ra_hms=r["ra"],dec_dms=r["dec"],period_days=r["period"],
            epoch_hjd=r["hjd"],I_max=r["I"],depth_I_mag=r["depth"],
            depth_I_percent=round(100*(1-10**(-.4*r["depth"])),2),
            near_primary_early=e["near_primary"],near_primary_late=l["near_primary"],
            comparison_early=e["near_quadrature"],comparison_late=l["near_quadrature"],
            detector_early=next(iter(e["detectors"])),detector_late=next(iter(l["detectors"])),
            gaia_count_1_2arcsec=len(gaia),
            closest_gaia_arcsec=round(gaia[0]["r"],3) if gaia else ""))
    assert len(rows)==len(set(r["ogle"] for r in rows))==coverage["counts"]["individual_screen"]==27
    return rows


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--check",action="store_true")
    args=p.parse_args()
    cohort=build()
    out=StringIO()
    writer=csv.DictWriter(out,fieldnames=list(cohort[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(cohort)
    dest=HERE/"sample.csv"
    if args.check:
        assert out.getvalue()==dest.read_text(encoding="utf-8")
    else:
        dest.write_text(out.getvalue(),encoding="utf-8",newline="\n")
    blind=[r for r in cohort if r["role"]=="prospective"]
    assert len(blind)==25
    for rows in [cohort,blind]:
        depths=[r["depth_I_percent"] for r in rows]
        print("systems",len(rows),"depth %", min(depths),median(depths),max(depths))
        print("detector changes",sum(r["detector_early"]!=r["detector_late"] for r in rows))
        print("Gaia counts for 0,1,2+ entries", [sum(min(2,r["gaia_count_1_2arcsec"])==k for r in rows)
                                                     for k in range(3)])
        print("target-exposures",len(rows)*795,"near primary",sum(r["near_primary_early"]+r["near_primary_late"] for r in rows))
