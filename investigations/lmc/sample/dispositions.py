"""Give every prospective object an explicit disposition, even with zero target trials."""
import argparse
import csv
import io
from audit import HERE, rows, read


def build():
    summary=read("control_decision")
    positions={x["field"]:x for x in summary["astrometry"]}
    recover=read("recovery")
    flags={r["target"]:r["flag"] for r in rows("optical_windows") if r["flag"]!="no_reference_warning"}
    for star in rows("sample"):
        if star["role"]!="prospective":
            continue
        key="-".join(star["detector_"+d].zfill(2) for d in ("early","late"))
        s=positions[key]
        reasons=[]
        if s["nmatched"]<5:
            reasons.append("few_matches")
        if s["floor"] is None or s["floor"]>=.10:
            reasons.append("astrometry")
        assert (not reasons)==s["pass"]
        if not recover["passes"]:
            reasons.append("recovery")
        yield dict(ogle=star["ogle"],field=key,changes_detector=int(key[:2]!=key[-2:]),
                   optical=flags.get(star["ogle"],"no_reference_warning"),matched=s["nmatched"],
                   switches=s["nswitch"],floor_arcsec=s["floor"],field_pass=int(s["pass"]),
                   status="unresolved" if reasons else "awaiting_protocol",reasons="|".join(reasons),
                   new_target_images_examined=0)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--check",action="store_true")
    args=p.parse_args()
    out=list(build())
    assert len(out)==25
    buf=io.StringIO()
    w=csv.DictWriter(buf,fieldnames=list(out[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(out)
    path=HERE/"dispositions.csv"
    if args.check:
        assert path.read_text()==buf.getvalue()
    else:
        path.write_text(buf.getvalue(),encoding="utf-8",newline="\n")
    print("Prospective",len(out),"field pass",sum(r["field_pass"] for r in out),
          "with detector change",sum(r["changes_detector"]*r["field_pass"] for r in out),
          "unresolved",sum(r["status"]=="unresolved" for r in out))
