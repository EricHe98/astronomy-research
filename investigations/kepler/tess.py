"""Test whether TESS has the positional precision to distinguish the Kepler-132 stars."""
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import re

from astropy.io import fits
import requests
from difference import np, events, phases, CACHE, OUT, save
from paired_check import PHASES

SECTORS = [40,41,53,54,74,80,81]
TIC = 237158274


def sector(number):
    sub = f"https://archive.stsci.edu/missions/tess/tid/s{number:04d}/0000/0002/3715/8274/"
    page = requests.get(sub,timeout=45)
    page.raise_for_status()
    files = sorted(set(re.findall(r"tess\d+-s\d+-0000000237158274-\d+-s_lc\.fits",page.text)))
    if not files:
        raise ValueError("Check the sector directory")
    lc = files[-1]
    tp = lc.replace("_lc.","_tp.")
    meta = dict(sector=number)
    for key,name in [("lc",lc),("tp",tp)]:
        path = CACHE/(name+(".head" if key=="tp" else ""))
        if not path.exists():
            r = requests.get(sub+name,headers={"Range":"bytes=0-57599"} if key=="tp" else {},timeout=60)
            r.raise_for_status()
            if key=="tp" and (r.status_code!=206 or len(r.content)!=57600):
                raise IOError("Incorrect TESS header range")
            path.write_bytes(r.content)
        meta[key] = dict(url=sub+name,bytes=path.stat().st_size,sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    with (CACHE/(tp+".head")).open("rb") as f:
        pri = fits.Header.fromfile(f)
        head = fits.Header.fromfile(f)
        assert pri["TICID"]==TIC and pri["SECTOR"]==number and head["TTYPE5"]=="FLUX"
        wcs = np.array([[head[f"{i}CDLT5"]*head[f"{i}{j}PC5"]*3600 for j in [1,2]] for i in [1,2]])
    with fits.open(CACHE/lc) as h:
        a = h[1].data
        assert h[0].header["TICID"]==TIC and h[0].header["SECTOR"]==number
        assert h[1].header["BJDREFI"]==2457000 and abs(h[1].header["TIMEDEL"]*86400-120)<.01
        t = a["TIME"].astype(float)+2167
        moments = np.stack([a[f"MOM_CENTR{i}"].astype(float)-a[f"POS_CORR{i}"] for i in [1,2]],axis=1)
        light = a["SAP_FLUX"].astype(float)
        good = (a["QUALITY"]==0)&np.isfinite(t+light+moments.sum(1))
        meta["good"] = int(good.sum())
        m = moments[good]
        sky = (m-np.median(m,axis=0))@wcs.T
        data = np.column_stack([1e6*(light[good]/np.median(light[good])-1),sky])
        return meta,t[good],data


def main():
    with (CACHE/"dr25.csv").open() as inp:
        eph = {int(z["kepoi_name"][-2:]):z for z in csv.DictReader(inp) if z["kepid"]=="6021275"}
    vec = np.array(json.loads((OUT/"geometry_check.json").read_text())["284"]["vector2011"])
    with ThreadPoolExecutor(3) as pool:
        rows = list(pool.map(sector,SECTORS))
    blocks = [dict(t=t,flux=y,sigma=np.ones(3),cadence=120/86400,ephemeris=eph,
                   folded={i:phases(t,r) for i,r in eph.items()}) for meta,t,y in rows]
    def stack(i,phase):
        summaries = [events(b,i,phase=phase) for b in blocks]
        y = np.vstack([v for v,w,ids in summaries])
        w = np.concatenate([w for v,w,ids in summaries])
        avg = np.average(y,weights=w,axis=0)
        return len(w),np.array([avg[0],avg[1:]@vec/np.linalg.norm(vec)*1e6])
    output = dict(tic=TIC,metadata=[z[0] for z in rows],phases=PHASES.tolist(),signals={})
    for i in (1,2,3):
        n,a = stack(i,0)
        null = np.array([stack(i,p)[1] for p in PHASES])
        err = null.std(0,ddof=1)
        shift = np.linalg.norm(vec)*float(eph[i]["koi_depth"])
        output["signals"][i] = dict(n=n,depth_ppm=a[0],offset_microarcsec=a[1],off_sd=err.tolist(),
                                    expected_gap_microarcsec=shift,ratio=shift/err[1],displaced=null.tolist())
        print(i,n,np.round(a,1),np.round(err,1),"expected gap",round(shift,2),"ratio",round(shift/err[1],4))
    save(OUT/"tess.json",output)


if __name__=="__main__":
    main()
