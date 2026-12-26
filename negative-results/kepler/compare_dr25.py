"""Recreate the relative DR25 positions and compare with both Kepler reductions."""
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
E = HERE/"evidence"


def read(name):
    return json.loads((E/(name+".json")).read_text())


def pair_text(v):
    return ("("+", ".join(f"{n:+.3f}" for n in v)+")").replace("-","−")


def main():
    cat = {r["kepler_name"][-1]:r for r in read("dr25_comparison")["rows"] if r["kepid"]=="6021275"}
    halves = [read("results_"+s)["284"] for s in ("early","late")]
    axis = read("geometry_check")["284"]["vector2011"]
    x,y = [n/math.hypot(*axis) for n in axis]
    report = (HERE/"README.md").read_text(encoding="utf-8")
    for result in read("gates")["0.05"]:
        if result["koi"]!=284:
            continue
        i,j = result["pair"]
        a,b = [" dcb"[key] for key in (i,j)]
        def delta(field):
            return float(cat[a][field])-float(cat[b][field])
        def sigma(field):
            return math.hypot(*[float(cat[t][field+"_err"]) for t in (a,b)])
        dx,dy = map(delta,("koi_dicco_mra","koi_dicco_mdec"))
        sx,sy = map(sigma,("koi_dicco_mra","koi_dicco_mdec"))
        along,cross = x*dx+y*dy,x*dy-y*dx
        along_sigma,cross_sigma = math.hypot(x*sx,y*sy),math.hypot(y*sx,x*sy)
        positions = []
        for half in halves:
            u,v = [half["signals"][str(k)]["position"] for k in (i,j)]
            positions.append([first-second for first,second in zip(u,v)])
        cells = [a+" − "+b, f"({dx:+.2f}, {dy:+.2f})",*map(pair_text,positions),
                 f"{along:+.3f} ± {along_sigma:.3f}",
                 f"{result['combined'][0]:+.3f} ± {result['errors'][0]:.3f}"]
        row = ("| "+" | ".join(cells)+" |").replace("-","−")
        assert row in report,row
        print(a,b,"DR25 along",along,along_sigma,"cross",cross,cross_sigma)


if __name__=="__main__":
    main()
