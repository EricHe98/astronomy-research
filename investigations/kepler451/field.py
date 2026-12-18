"""Single larger context image of the binary and nearest 2MASS source."""
from hashlib import sha256
from functools import lru_cache
import json
import numpy as np
from preflight import HERE,CACHE,table,STAR
from roman_frames import RomanImage


def main():
    meta=json.loads((HERE/"F213_target_files.json").read_text())
    key=next(m["file"] for m in meta if m["block"]==4)
    base=CACHE/"field.npz"
    if not base.exists():
        gaia=table("gaia")[0].iloc[:2]
        assert gaia.Source.tolist()==[STAR,"2080063931451892352"]
        dec=gaia.DE_ICRS.to_numpy()
        ra=gaia.RA_ICRS.to_numpy()+gaia.pmRA.to_numpy()*10.8/3.6e6/np.cos(np.deg2rad(dec))
        dec=dec+gaia.pmDE.to_numpy()*10.8/3.6e6
        im=RomanImage(key,1043)
        im.read=lru_cache(maxsize=320)(im.read)
        try:
            x,y=im.meta["wcs"].invert(ra,dec,with_bounding_box=False)
            x0,y0=int(round(x.mean()))-89,int(round(y.mean()))-89
            data=im.patch("data",x0,y0,179)
            dq=im.patch("dq",x0,y0,179)
            np.savez_compressed(base,data=data,dq=dq,x=x-x0,y=y-y0,x0=x0,y0=y0,exposure=key)
        finally:
            im.read.cache_clear()
            im.close()
    with np.load(base) as f:
        assert str(f["exposure"])==key
        info=dict(file=key,x0=int(f["x0"]),y0=int(f["y0"]),x=f["x"].tolist(),y=f["y"].tolist(),
                  data_sha=sha256(f["data"].tobytes()).hexdigest(),dq_sha=sha256(f["dq"].tobytes()).hexdigest())
    (HERE/"field.json").write_text(json.dumps(info,indent=2)+"\n")
    print(info)


if __name__=="__main__":
    main()
