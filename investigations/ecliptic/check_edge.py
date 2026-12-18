"""Recalculate every frozen contrast statistic from the released per-frame table."""
import csv
import json
import math
from pathlib import Path
from statistics import mean, median

OUT = Path(__file__).resolve().parent / "evidence"


def verify(rows, expected):
    valid = {}
    for key in rows[0]:
        if not key.startswith("dy_"):
            continue
        values = [float(r[key]) for r in rows if r[key]]
        if len(values) >= .8 * len(rows):
            valid[key] = mean(values)
    target = valid.pop("dy_0")
    middle = median(valid.values())
    scatter = 1.4826 * median(abs(y-middle) for y in valid.values())
    score = (target-middle)/scatter
    higher = sum(y >= target for y in valid.values())
    if (len(valid) != expected["controls"] or higher != expected["controls_at_least_as_high"]
            or not math.isclose(score, expected["robust_score"], abs_tol=1e-9)
            or not math.isclose(target-middle, expected["excess_uJy"], abs_tol=1e-12)):
        raise ValueError("Photometry does not match released values")
    return score, higher


def verify_registration():
    registration = json.loads((OUT / "nmsr08_field_registration.json").read_text())
    mapping = json.loads((OUT / "nmsr08_field_mapping.json").read_text())
    centers = json.loads((OUT / "nmsr08_secondary.json").read_text())["primary_reference_centers"]
    sources = registration["sources"]
    if len({row["index"] for row in sources}) != registration["matched"] or len(sources) != 24:
        raise ValueError("Field sample changed")
    for b in ("f146", "f106", "f158"):
        frames = json.loads((OUT / f"nmsr08_{b}_photometry.json").read_text())["used"]
        if mapping["frames"][b] != frames:
            raise ValueError("Field and target samples differ")
    wcs = mapping["median_xy"]
    for b, expected in registration["summary"].items():
        for axis in (0,1):
            offsets = []
            for row in sources:
                i = row["index"]
                observed = row["fits"][b][axis] - row["fits"]["f146"][axis]
                offsets.append(observed - (wcs[b][i][axis] - wcs["f146"][i][axis]))
            center = median(offsets)
            drift = (centers[b]["centroid_and_width_pix"][axis] -
                     centers["f146"]["centroid_and_width_pix"][axis])
            for k, value in (("field_median",center), ("target_drift",drift),
                             ("robust_scatter",1.4826*median(abs(x-center) for x in offsets)),
                             ("drift_minus_median",drift-center)):
                if not math.isclose(value,expected[k][axis],abs_tol=1e-9):
                    raise ValueError(f"Inconsistent {k} for {b}")
        print(f"{b} horizontal drift relative to F146, field {expected['field_median'][0]:.3f}, "
              f"target {expected['target_drift'][0]:.3f} pixels")


def main():
    with (OUT / "nmsr08_samples_uJy.csv").open(newline="") as f:
        data = list(csv.DictReader(f))
    for band,n in (("f146",24),("f106",48),("f158",12)):
        ref = json.loads((OUT / f"nmsr08_{band}_photometry.json").read_text())
        for kind in ("outside","inside"):
            rows = [r for r in data if r["band"] == band and r["path"] == kind]
            if len(rows) != n or [r["dataset"] for r in rows] != ref["used"]:
                raise ValueError("Wrong sample")
            truth = ref["paths"][kind]
            z, higher = verify(rows, truth["full"])
            halves = [verify(rows[i*n//2:(i+1)*n//2],truth["halves"][i])[0] for i in (0,1)]
            if (z >= 5 and higher == 0 and min(halves)>0) != truth["passes_screen"]:
                raise ValueError("Decision mismatch")
            print(f"{band} {kind}: n={n}, score={z:.2f}, halves={halves[0]:.2f}/{halves[1]:.2f}")
    verify_registration()


if __name__ == "__main__":
    main()
