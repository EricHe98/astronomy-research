"""Roman 1018 image cutouts to separate the origins of the primary and secondary signals."""
from concurrent.futures import ThreadPoolExecutor
import argparse
import sys
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from catalogues import visits
from windows import *
sys.path.insert(0,str(HERE.parents[1]/"scripts"))
from roman_cutout import RomanImage

LEAD="OGLE-LMC-DSCT-08375"
PATCH=C/"images-08375"
SECOND="OGLE-LMC-DSCT-08358"
THIRD="OGLE-LMC-DSCT-08808"
MISSED=("OGLE-LMC-DSCT-08156","OGLE-LMC-DSCT-08740")
TESTED=[LEAD,SECOND,THIRD,*MISSED]


def tested_index(z,star,block):
    if star in MISSED:
        row=read("positions").set_index("id").loc[star]
        assert row.lost_repeat and row.late_secondary_gate
        return np.flatnonzero(z["row"]==row[block+"_best_row"]).item()
    return np.flatnonzero(z["role"]=="target").item()


def cutout_dir(target):
    return C/("images-"+target[-5:])


def label_for(block,target):
    return block if target==LEAD else target[-5:]+"_"+block


SIDE=49


def patch(item):
    a,ra,dec,folder=item
    key=a.fileSetName
    loc=folder/(key+".npz")
    if loc.exists():
        return
    image=RomanImage(key,program=1018)
    try:
        wcs=image.meta["wcs"]
        x,y=wcs.invert(ra,dec,with_bounding_box=False)
        x0,y0=int(round(x))-SIDE//2,int(round(y))-SIDE//2
        r,d=wcs(np.array([x,x+1,x]),np.array([y,y,y+1]))
        jac=3600*np.array([(r[1:]-r[0])*np.cos(np.deg2rad(dec)),d[1:]-d[0]])
        stamps={name:image.patch(name,x0,y0,SIDE) for name in ("data","dq","err")}
        exp=image.meta["exposure"]
        t0,t1=[Time(str(exp[k]),scale="utc") for k in ["start_time","end_time"]]
        mid=t0+(t1-t0)/2
        eph=image.meta["ephemeris"]
        assert str(eph["ephemeris_reference_frame"])=="ICRS/BCRS"
        xyz=np.array([eph["spatial_"+c] for c in "xyz"])
        vel=np.array([eph["velocity_"+c] for c in "xyz"])
        dt=(mid.mjd-float(eph["time"]))*86400
        assert abs(dt)<300 and 1.4e8<np.linalg.norm(xyz)<1.6e8
        sun=get_body_barycentric("sun",mid).xyz.to_value("km")
        corr=unit(ra,dec)@(xyz+vel*dt-sun)/299792.458
        row=dict(date=a.date,step=a.step,name=key,mid=str(mid),hjd=mid.jd+corr/86400,
                 jac=jac.tolist(),x=x-x0,y=y-y0,x0=x0,y0=y0,etag=image.etag,version=image.version,
                 header=image.header_hash,transferred=image.transferred,
                 sha256=sha256(b"".join(v.tobytes() for v in stamps.values())).hexdigest())
        temp=loc.with_suffix(".part")
        with temp.open("wb") as out:
            np.savez(out,meta=json.dumps(row),**stamps)
        temp.replace(loc)
    finally:
        image.close()


def run(block,workers,limit=None,target=LEAD):
    folder=cutout_dir(target)
    s=read("targets").set_index("id").loc[target]
    folder.mkdir(exist_ok=True,parents=True)
    x=visits()
    v=x[(x.date==block)&(x.sca==s[block+"_det"])].sort_values("step")
    assert len(v)==s[block]
    if limit is not None:
        v=v.iloc[:limit]
    jobs=[(a,s.ra,s.dec,folder) for a in v.itertuples() if not (folder/(a.fileSetName+".npz")).exists()]
    print(len(jobs),"missing",flush=True)
    with ThreadPoolExecutor(workers) as pool:
        for i,_ in enumerate(pool.map(patch,jobs),1):
            if i==1 or i%40==0:
                print(block,i,flush=True)
    rows=[]
    for name in v.fileSetName:
        with np.load(folder/(name+".npz")) as f:
            rows.append(json.loads(str(f["meta"])))
    print("cutouts",len(rows),"downloaded MB",round(sum(row["transferred"] for row in rows)/1.e6,2))
    if not limit:
        save(pd.DataFrame(rows).drop(columns="transferred"),"images_"+label_for(block,target))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("block",choices=["early","late"])
    p.add_argument("--workers",type=int,default=4)
    p.add_argument("--limit",type=int)
    p.add_argument("--target",choices=TESTED,default=LEAD)
    args=p.parse_args()
    run(args.block,args.workers,args.limit,args.target)
