"""Convert timing offsets to conditional eccentricity scales, not an orbital fit."""
import json
from math import pi
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE/(name+".json")).read_text())


def main():
    groups = read("profiles")["I"]
    maximum = max(groups,key=lambda g:abs(g["main"]["D"]))
    assert maximum==groups[-1]
    projected = maximum["main"]["D"]*pi/2
    optical = [row[2]*pi/2 for row in maximum["bootstrap"]["quantiles"]]
    roman = read("roman")["1.5"]
    infrared = roman["main"]["D"]*pi/2
    models = read("clock")
    print("Optical projection",projected,"bootstrap percentiles",optical)
    print("Roman projection",infrared,"percentiles",
          [q*pi/2 for q in roman["resampling"]["percentiles"]])
    for model in ("nominal","free_offset"):
        print(model,models[model][0]["amplitude"]*pi/2)
    report = (HERE/"README.md").read_text(encoding="utf-8")
    for value in (f"{projected:.5f}",f"{infrared:.5f}",f"{optical[0]:.4f}",f"{optical[-1]:.4f}",
                  f"{models['nominal'][0]['amplitude']*pi/2:.4f}"):
        assert value in report,value
    assert optical[0]<.036<optical[-1]


if __name__=="__main__":
    main()
