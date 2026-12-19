"""Mid-exposure times and design sensitivity for the extra, sparse F146 observations. No flux access."""
from visit_audit import fetch
from counterpart_images import FOUR
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
import asdf,io
from concurrent.futures import ThreadPoolExecutor
from windows import read,save,np,pd,sha256,C,unit


def measure(r,buf,star):
    with asdf.open(io.BytesIO(buf),lazy_load=True,memmap=False,lazy_tree=True) as data:
        meta=data["roman"]["meta"]
        exp=meta["exposure"]
        t0,t1=[Time(str(exp[k]),scale="utc") for k in ("start_time","end_time")]
        mid=t0+(t1-t0)/2
        eph=meta["ephemeris"]
        frame=str(eph["ephemeris_reference_frame"])
        assert frame in ("ICRS/BCRS","EME2000")
        xyz=np.array([eph["spatial_"+c] for c in "xyz"])
        vel=np.array([eph["velocity_"+c] for c in "xyz"])
        dt=(mid.mjd-float(eph["time"]))*86400
        assert 1.4e8<np.linalg.norm(xyz)<1.6e8
        sun=get_body_barycentric("sun",mid).xyz.to_value("km")
        earth=get_body_barycentric("earth",mid).xyz.to_value("km")
        vector=unit(star.late_ra,star.late_dec)
        geo=vector@(earth-sun)/299792.458
        sc=xyz+vel*dt
        header=vector@(sc-sun)/299792.458
        gap=np.linalg.norm(sc-earth)
        use=frame=="ICRS/BCRS" and abs(dt)<300 and gap<4.e6
        corr=header if use else geo
        return dict(id=r.id,name=r.fileSetName,program=r.program,sca=r.sca,date=r.date,
                    duration=float(exp["effective_exposure_time"]),mid=str(mid),hjd=mid.jd+corr/86400,
                    header=sha256(buf).hexdigest(),problem=exp.get("data_problem"),frame=frame,
                    clock="Roman" if use else "Earth",distance_km=gap,dt_s=dt,trial_s=header-geo,
                    truncated=exp.get("truncated"),engineering=exp.get("engineering_quality"))


def run():
    (C/"additional_headers").mkdir(exist_ok=True)
    d=read("additional_frames").query("eligible")
    once=d.drop_duplicates("fileSetName")
    g=read("guide").set_index("id")
    with ThreadPoolExecutor(4) as pool:
        files=dict(zip(once.fileSetName,pool.map(fetch,once.fileSetName,once.program)))
    times=pd.DataFrame([measure(a,files[a.fileSetName],g.loc[a.id]) for a in d.itertuples()])
    times=times.sort_values(["id","hjd"])
    save(times,"additional_times")
    print(times.groupby(["program","clock"])[["duration","dt_s","distance_km","trial_s"]].agg(["min","max"]).round(3).to_string())
    ref=read("primary_checks").query("role=='optical'").set_index("id")
    stars=pd.concat([read(n+"_late") for n in ("stars","neighbours")])
    for key in FOUR:
        a=ref.loc[key]
        q=times[times.id.eq(key)].copy()
        refstar=g.loc[key]
        r=stars[(stars.id==key)&stars.row.eq(refstar.late_best_row)].iloc[0]
        t=q.hjd-read("images_late").hjd.iloc[0]
        y=a.all_primary*np.cos(2*np.pi*(a.f*t-a.all_phase))
        e=r.scatter*np.sqrt(read("visits").seconds.median()/q.duration)
        print(key,len(q),q.date.nunique(),"scatter",round(r.scatter,4),"effective",round(e.median(),4))
        for cols in (["program"],["program","sca"],["program","date","sca"]):
            d=y-y.groupby([q[c] for c in cols]).transform("mean")
            print(cols,round(np.linalg.norm(d/e),2),round(np.sqrt(np.mean(d**2)),4))


if __name__=="__main__":
    run()
