"""Fixed five-position test in the September 29–30 guided observations."""
import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from discovery_frames import BASE, OUT, write
from registration import catalog, correlate, highpass, image, peaks, tie, transform

PREDICTIONS = dict(A=[.342,-.532], B=[-.878,-.068], C=[-.677,.486], D=[-.495,-.670], E=[-.060,.541])
GUIDED = BASE.parent/"guided"


def analyze(task):
    i,f,ref,stars,en = task
    d = image(f,GUIDED)
    row = dict(index=i+1,dataset=f["dataset"],central_quality=f["used"],
               **correlate(highpass(d),ref),exclusions=[])
    if not f["used"]:
        row["exclusions"].append("central mask")
    if row["peak"]<=.75:
        row["exclusions"].append("correlation")
    try:
        t = tie(f,d,stars,en)
    except ValueError as error:
        if not str(error).startswith(("Too few field peaks","Only ")):
            raise
        row["exclusions"].append(str(error))
        return row
    row["gaia_tie"] = t
    if t["loo_median_arcsec"]>.06:
        row["exclusions"].append("registration")
    fits = peaks(d,inner=True)
    pos = transform(f,fits[:,:2])-t["offset"]
    row["peaks"] = [dict(en_arcsec=p.tolist(),xy=fit[:2].tolist(),width_pix=float(fit[2]),
                         peak_uJy_pixel=float(fit[3]),scatter=float(fit[4]))
                    for p,fit in zip(pos,fits) if np.linalg.norm(p)<=1.]
    return row


def summarize(rows, include_masked=False):
    used = [r for r in rows if not r["exclusions"] or (include_masked and r["exclusions"]==["central mask"])]
    denominators = [sum(r["index"]<=18 for r in used),sum(r["index"]>18 for r in used)]
    output = {}
    for key,forecast in PREDICTIONS.items():
        samples = [[],[]]
        distances = []
        multiple = []
        for row in used:
            matches = [(np.linalg.norm(np.array(g["en_arcsec"])-forecast),g["en_arcsec"]) for g in row["peaks"]]
            matches = sorted(pair for pair in matches if pair[0]<=.12)
            if len(matches)>1:
                multiple.append(row["index"])
            if matches:
                samples[int(row["index"]>18)].append(matches[0][1])
                distances.append(matches[0][0])
        n = [len(x) for x in samples]
        positions = [np.median(x,axis=0).tolist() if x else None for x in samples]
        separation = float(np.linalg.norm(np.subtract(*positions))) if min(n) else None
        residual = float(np.median(distances)) if distances else None
        passed = (min(denominators)>=8 and all(k>=.6*d for k,d in zip(n,denominators))
                  and residual<=.08 and separation<.033)
        output[key] = dict(matched=n,half_positions=positions,half_difference=separation,
                           median_distance=residual,multiple_matches=multiple,passes=bool(passed))
    return dict(usable=denominators,meets_sample_minimum=min(denominators)>=8,tests=output)


def main():
    data = json.loads((OUT/"guided_frames.json").read_text())
    frames = data["frames"]
    if len(frames)!=35:
        raise ValueError("Wrong sample")
    stars,en = catalog(data["icrs_deg"])
    ref = highpass(image(frames[0],GUIDED))
    with ProcessPoolExecutor(3) as pool:
        rows = list(pool.map(analyze,[(i,f,ref,stars,en) for i,f in enumerate(frames)]))
    primary = summarize(rows)
    alternate = summarize(rows,True)
    write(OUT/"guided_result.json",dict(predictions=PREDICTIONS,primary=primary,
                                        without_central_mask_cut=alternate,frames=rows))
    print("usable frames",primary["usable"],"with mask restriction lifted",alternate["usable"])
    for key,test in primary["tests"].items():
        print(key,test,"alternative",alternate["tests"][key]["matched"])
    print("excluded",[(r["index"],r["exclusions"]) for r in rows if r["exclusions"]])


if __name__=="__main__":
    main()
