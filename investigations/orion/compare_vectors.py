"""Project published proper motions and check the comparison table offline."""
from math import sin,cos,radians,dist
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent


def vector(v):
    return ("("+", ".join(f"{n:+.3f}" for n in v)+")").replace("-","−")


def main():
    report = (HERE/"README.md").read_text(encoding="utf-8")
    predictions = json.loads((HERE/"regions_WFI16.json").read_text())
    primary = json.loads((HERE/"prior.json").read_text())
    measured = json.loads((HERE/"result.json").read_text())["regions"]
    for item in measured:
        key = item["identifier"]
        if isinstance(key,str):
            expect = primary[key]["expected_motion"]
            assert vector(expect) in report
            for detector in item["detectors"]:
                assert vector(detector["vector"]) in report
            print(key,vector(expect))
            continue
        row, = [r for r in predictions if r["number"]==key]
        shift,angle = row["catalog"][-2:]
        factor = shift*4.02*365.25/(56290-54165)
        predicted = [factor*sin(radians(angle)),factor*cos(radians(angle))]
        assert dist(predicted,row["expect"])<1e-10
        mean = [sum(pair)/2 for pair in zip(*(d["vector"] for d in item["detectors"]))]
        assert dist(mean,item["vector"])<1e-10
        text = (f"| Iron {key} | {shift:.2f}″ / {angle}° | {vector(predicted)} | "
                f"{vector(mean)} | {dist(predicted,mean):.3f}")
        assert text in report,text
        print(key, "predicted",predicted,"measured",mean,"residual",dist(predicted,mean))


if __name__=="__main__":
    main()
