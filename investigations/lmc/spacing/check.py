"""Recalculate the main timing comparisons from the released tables. No network."""
from pathlib import Path
import json
import numpy as np

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE/(name+".json")).read_text())


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    optical = read("profiles")
    rows = optical["I"]
    assert [r["n"] for r in rows]==[618,293,2453,2406]
    assert all(r["bootstrap"]["valid"]>=790 for r in rows)
    for key in ("main","fourier","free_slope","gaussian","narrow"):
        D = []
        for epoch in rows:
            result = epoch[key]
            a,b = result["centers"]
            np.testing.assert_allclose(b-a,result["D"])
            D.append(b-a)
        assert D[1]<-.01 and D[2]>.01 and D[3]-D[0]>.01
    change = optical["late_minus_early"]
    np.testing.assert_allclose(rows[3]["main"]["D"]-rows[0]["main"]["D"],change["point"])
    assert change["point"]/change["bootstrap"]["sd"][2]>5
    diagnostics = read("diagnostics")
    assert all(x["usable"]==500 and x["equal_or_larger"]==0 for x in diagnostics["null"])
    for k in (0,1):
        assert diagnostics["epochs"][1]["parity"][k]["D"]<-.01
        assert diagnostics["epochs"][3]["parity"][k]["D"]>.02
    asym = read("asymmetry")
    assert asym[1]["asymmetric"]<-.01 and asym[3]["asymmetric"]>.02
    assert abs(asym[0]["asymmetric"]-asym[0]["symmetric"])>.01
    overlap = read("overlap")
    for k in ("15","45","90","neighbor_mask"):
        assert overlap[1][k]["D"]<-.01 and overlap[3][k]["D"]>.02
    clock = read("clock")
    assert 17<clock["nominal"][0]["years"]<18
    assert min(r["extrapolated_D"] for r in clock["omit_season"].values())<.006
    old = {r["dataset"] for name in ("../frames_late","../frames_extra") for r in read(name)}
    jobs = read("visits")
    frames = read("manifest")
    assert len({r["dataset"] for r in frames})==136
    assert len(old)==123 and old.isdisjoint(r["dataset"] for r in frames)
    assert [(r["dataset"],r["index"]) for r in jobs]==[(r["dataset"],r["index"]) for r in frames]
    assert min(r["clearance"] for r in jobs)>=2.1
    data = read("photometry")
    t = np.array([r["hjd"][0] for r in frames])
    np.testing.assert_allclose(t,data["time"],rtol=0,atol=1e-8)
    ep = read("../catalog")["entries"]["OGLE-LMC-ECL-31706"]["current"]
    period = ep["period"]
    p = ((t-ep["hjd"])/period+.5)%1-.5
    np.testing.assert_allclose(p,data["phase"],atol=1e-8)
    result = read("roman")
    for radius in ("1.5","2.1"):
        r = result[radius]
        f = np.asarray(data["apertures"][radius]["flux"],float)
        assert np.isfinite(f[:,0]).sum()==r["n"]
        for method in ("main","slope","gaussian"):
            z = r[method]
            a,b = [v["params"][0] for v in z["fits"]]
            np.testing.assert_allclose(b-a,z["D"])
        for j,c in enumerate((-.002,.02)):
            x = (p-.5*j+.5)%1-.5
            depth = 1-np.nanmedian(f[abs(x-c)<.04],axis=0)/np.nanmedian(f[(abs(x)>.095)&(abs(x)<.13)],axis=0)
            np.testing.assert_allclose(depth,[r["depths"][j],r["neighbor"][j]])
    assert len(result["checks"])==6 and all(result["checks"].values())
    ci = result["1.5"]["resampling"]
    assert ci["n"]>=720 and ci["percentiles"][0]>.010
    assert .015<result["1.5"]["main"]["D"]<.029
    assert max(abs(np.asarray(result["1.5"]["main"]["centers"])-[-.002,.020]))<.007
    gaps = read("gaps")
    for radius in ("1.5","2.1"):
        subset = gaps[radius]["reserved"]
        a,b = [r["hjd"] for r in subset["centers"]]
        np.testing.assert_allclose(.5+(b-a)/period,result[radius]["main"]["D"],atol=1.e-8)
    print("I-band change in minutes",round(change["point"]*period*1440,2))
    print("F146 spacing offset in minutes",round(result["1.5"]["main"]["D"]*period*1440,2))
    print("Fixed criteria",result["checks"])


if __name__=="__main__":
    main()
