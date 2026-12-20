"""Check WCS residuals on surrounding Gaia sources independently of the aperture ensemble."""
import csv
import json
import numpy as np
from catalog import offset
from optical import CACHE,save
from frames import TARGET,FIELD,HERE,load
from field import xy,en,peak


def neighbors():
    rows = {}
    for name in FIELD:
        lines = (CACHE/"gaia"/(name+".tsv")).read_text(encoding="utf-8",errors="replace").splitlines()
        table = [s for s in lines if s.strip() and not s.startswith("#")]
        for row in list(csv.DictReader(table,delimiter="\t"))[2:]:
            r = {k:v.strip() for k,v in row.items()}
            if not r["pmRA"] or not r["pmDE"] or not r["RUWE"] or float(r["RUWE"])>=1.4:
                continue
            v = offset([float(r["RA_ICRS"]),float(r["DE_ICRS"])],TARGET[0])
            v += np.array([float(r["pmRA"]),float(r["pmDE"])])*10.9/1000
            if min(np.linalg.norm(v-offset(z,TARGET[0])) for z in TARGET)>1.35:
                rows[r["Source"]] = v
    return rows


def main():
    refs = neighbors()
    positions = np.array(list(refs.values()))
    output = {}
    for stage in ["early","late","extra","color"]:
        b = list(load(stage))
        result = []
        for i in np.linspace(0,len(b)-1,6).astype(int):
            r,d,q,_ = b[i]
            z = xy(r,positions)
            residuals = {}
            for key,pos in zip(refs,z):
                center = peak(d,q,pos)
                if center is not None:
                    delta = en(r,center)-refs[key]
                    if np.linalg.norm(delta)<.16:
                        residuals[key] = delta.tolist()
            sep = np.array(list(residuals.values()))
            if len(sep)<5:
                raise ValueError("Insufficient registration references")
            bias = np.median(sep,axis=0)
            result.append(dict(index=r["index"],dataset=r["dataset"],n=len(sep),bias=bias.tolist(),
                               scatter=float(np.median(np.linalg.norm(sep-bias,axis=1)))))
        output[stage] = result
        print(stage,min(z["n"] for z in result),max(np.linalg.norm(z["bias"]) for z in result),
              np.median([z["scatter"] for z in result]))
    save("astrometry.json",output)


if __name__=="__main__":
    main()
