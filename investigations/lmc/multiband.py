"""Independent PID 1006 out-of-eclipse imaging to check resolved flux ratios."""
from concurrent.futures import ThreadPoolExecutor
import json
import numpy as np
from frames import FIELD, HERE, STORE, frame, load
from optical import save
from field import phases,xy,en,register,aperture,peak
from validation import reference

BANDS = {"f062":2,"f087":8,"f146":7}
# The six earliest common visits with both positions well inside WFI15.
# Visits 5–10 move the field off this detector.
VISITS = (1,2,3,4,11,12)


def main():
    STORE.mkdir(exist_ok=True,parents=True)
    sky = reference()
    catalog = json.loads((HERE/"catalog.json").read_text())["entries"]
    jobs = [(j,f"r010060100100100{n}{j:03d}_0001_wfi15_{band}") for band,n in BANDS.items() for j in VISITS]
    with ThreadPoolExecutor(2) as pool:
        meta = list(pool.map(frame,jobs))
    save("frames_color.json",meta)
    groups = list(load("color"))
    result = {}
    for band in BANDS:
        rows = [z for z in groups if z[0]["dataset"].endswith(band)]
        sh = register(rows,sky)
        ph = phases(rows,catalog)[:,0]
        assert np.all((abs(ph)>.15)&(abs(ph)<.36))
        centers = []
        ratios = {}
        for radius in (1.5,2.1,2.7):
            values = []
            for (r,d,q,e),s in zip(rows,sh):
                pts = xy(r,sky[:2])+s
                f = aperture(d,q,pts,radius)
                if radius==2.1:
                    fits = [peak(d,q,z) for z in pts]
                    if all(z is not None for z in fits):
                        centers.append(en(r,np.array(fits)-s))
                values.append(float(f[1]/f[0]) if np.isfinite(f).all() else None)
            ratios[str(radius)] = values
        print(band,len(centers),np.round(ph,3),np.round(np.nanmedian(np.array(list(ratios.values()),float),axis=1),3))
        result[band] = dict(phase=ph.tolist(),centers=np.asarray(centers).tolist(),legacy_over_current=ratios)
    save("multiband.json",result)


if __name__=="__main__":
    main()
