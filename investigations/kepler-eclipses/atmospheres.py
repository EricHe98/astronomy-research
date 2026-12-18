"""Post-test check of temperature identifiability with actual passbands and stellar atmospheres."""
from hashlib import sha256
from concurrent.futures import ThreadPoolExecutor
import time
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.io.votable import parse_single_table
from scipy.optimize import brentq
from basics import read,C,HERE,save

SVO="https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID="
CK="https://ssb.stsci.edu/trds/grid/ck04models/ckp00/"
BANDS=["g","r","i","W1","W2"]
TEMPS=np.arange(3500,9251,250)


def fetch(url,path):
    if not path.exists():
        for attempt in range(3):
            try:
                r=requests.get(url,timeout=80)
                r.raise_for_status()
                if len(r.content)<1000:
                    raise ValueError(url)
                path.write_bytes(r.content)
                break
            except (ValueError,requests.RequestException):
                if attempt==2:
                    raise
                time.sleep(3**attempt)
    return path


def curve(b):
    name=("WISE/WISE." if b.startswith("W") else "Palomar/ZTF.")+b
    f=fetch(SVO+name,C/(b+".xml"))
    obj=parse_single_table(f)
    params={p.name:p.value for p in obj.params}
    assert params["filterID"]==name
    q=obj.to_table()
    lam=np.asarray(q["Wavelength"],float)
    trans=np.asarray(q["Transmission"],float)
    # SVO metadata specify energy response for the WISE curves and photon response for ZTF.
    wt=trans*lam**int(params["DetectorType"])
    return lam,wt,dict(source=SVO+name,sha256=sha256(np.stack([lam,trans]).astype("<f8").tobytes()).hexdigest())


def model(t):
    name=f"ckp00_{t}.fits"
    f=fetch(CK+name,C/name)
    with fits.open(f) as h:
        q=h[1].data
        assert h[1].header["TUNIT1"]=="ANGSTROM"
        xyz=[np.array(q[k],float) for k in ["WAVELENGTH","g40","g45"]]
    return xyz,dict(source=CK+name,sha256=sha256(f.read_bytes()).hexdigest())


def grid():
    filters={b:curve(b) for b in BANDS}
    files=[t[2] for t in filters.values()]
    out=[]
    with ThreadPoolExecutor(3) as pool:
        for t,((wave,lo,hi),digest) in zip(TEMPS,pool.map(model,TEMPS)):
            files.append(digest)
            for label,flux in [("CK40",lo),("CK45",hi),("Planck",None)]:
                row=dict(model=label,T=t)
                for band,(lam,wt,_) in filters.items():
                    spectrum=np.interp(lam,wave,flux) if flux is not None else 1/lam**5/np.expm1(1.438777e8/(lam*t))
                    assert np.all(spectrum>0)
                    row[band]=np.log(np.trapezoid(wt*spectrum,lam)/np.trapezoid(wt,lam))
                out.append(row)
    save(pd.DataFrame(files),"model_files")
    t=pd.DataFrame(out)
    save(t,"surface_grid")
    return t


def infer(line,g,shift):
    t=line.Teff+shift
    z=2*(np.arctanh(line.r_A)-np.arctanh(line.w1_A))
    def log_brightness(temp):
        return np.array([np.interp(temp,g["T"],g[b]) for b in BANDS])
    ref=log_brightness(t)
    def error(temp):
        d=ref-log_brightness(temp)
        return d[1]-d[3]-z
    record=dict(KIC=line.KIC,group=line.group,model=g.model.iloc[0],shift=shift,T1=t)
    if not min(TEMPS)<=t<=max(TEMPS) or error(min(TEMPS))*error(max(TEMPS))>0:
        record["status"]="outside"
        return record
    tc=brentq(error,min(TEMPS),max(TEMPS))
    d=ref-log_brightness(tc)
    grey=2*np.arctanh(line.w1_A)-d[3]
    fit=np.tanh((d+grey)*.5)
    record.update(status="ok",T2=tc,ratio=tc/t,delta=t-tc,grey=np.exp(grey))
    for idx,b in enumerate(BANDS):
        record[b]=fit[idx]
        record[b+"_residual"]=getattr(line,b.lower()+"_A")-fit[idx]
    return record


def main():
    z=grid()
    p=read("physical").query("included")
    rows=[infer(a,g,dt) for a in p.itertuples() for _,g in z.groupby("model") for dt in [-500,0,500]]
    t=pd.DataFrame(rows)
    save(t,"atmospheres")
    a=t[t.group=="unequal"]
    print(a.groupby(["model","shift"])[["delta","ratio","g_residual","i_residual","W2_residual"]].median().round(4).to_string())
    print(a.groupby(["model","shift"]).delta.count().values)
    print("numbers overpredicting g",a[a["shift"]==0].groupby("model").g_residual.apply(lambda x:sum(x<0)))


if __name__=="__main__":
    main()
