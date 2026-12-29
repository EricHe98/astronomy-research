"""A fixed Gaia wave tested against ASAS-SN Sky Patrol V3. No cache on import."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from signal2 import bands, at, control

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "ground.npz"
IDS = {"wd":112636885, "n13":112641859, "n16":112636886,
       "n37":112641861, "n38":112641860, "sub":112636885}
CHANGED = "5548127053778611456"  # 13″ neighbour, DR3 5548127049466896000


def rebuild():
    import requests
    from obtain import get, C
    from signal2 import clean

    C.mkdir(parents=True, exist_ok=True)
    get(CHANGED)
    extra = pd.read_csv(C / (CHANGED + ".csv"), dtype={"source_id":str})
    assert extra.source_id.eq(CHANGED).all()
    out = {"gaia13": np.array(clean(extra))}
    root = C.parent / "sky35"
    root.mkdir(exist_ok=True)
    for tag, sid in IDS.items():
        args = dict(band="all", cols="lean", rows="all", aperture="default", format="csv")
        if tag == "sub":
            args["product"] = "sub"
        path = root / f"{sid}-{args.get('product','default')}.csv"
        if not path.exists():
            r = requests.get(f"https://asassn-v3.ifa.hawaii.edu/v3/stars/{sid}/lc",
                             params=args, timeout=90)
            r.raise_for_status()
            if not r.content.startswith(b"# "):
                raise ValueError("Expected a Sky Patrol CSV")
            path.write_bytes(r.content)
        d = pd.read_csv(path, comment="#").rename(columns={
            "native_quality":"quality", "flux_mjy":"flux", "flux_err_mjy":"flux_err"})
        assert d.bjd.is_unique and d.field.eq("F0819-30_2009").all()
        if tag == "sub":
            assert d.source_id.eq(sid).all()
            d["image_num"] = np.arange(len(d))
        else:
            assert f'"star_id":{sid}' in path.read_text(encoding="utf8")
            assert not d.duplicated(["camera", "image_num"]).any()
        d = d.query("band=='g' and quality==0 and flux_err>0").sort_values("bjd")
        assert len(d) > 3500 and np.isfinite(d[["flux","flux_err"]]).all().all()
        out[tag] = np.rec.fromarrays(
            [d.bjd-2400000.5, d.flux, d.flux_err, d.camera, d.image_num],
            names="t,f,e,cam,img", formats="f8,f4,f4,U2,i4")
    np.savez_compressed(ARCHIVE, **out)


def select(a):
    d = pd.DataFrame(a).astype({"f":float, "e":float})
    d["year"] = np.floor((d.t-57560)/365.25).astype(int)
    d["block"] = d.groupby(["cam","year"]).ngroup()
    med = d.groupby("block").f.transform("median")
    dev = (d.f-med).abs()
    mad = dev.groupby(d.block).transform("median")
    return d[dev < 6*np.maximum(1.4826*mad, d.e)]


def waves(phase, h=2):
    return np.column_stack([f(k*2*np.pi*phase)
                            for k in range(1,h+1) for f in (np.cos,np.sin)])


def fit(d, p, template=None, h=2):
    """Residualise both sides against the same weighted camera-season means."""
    t, y, e = (d[c].to_numpy() for c in ("t","f","e"))
    w = e**-2
    b = pd.factorize(d.block)[0]
    sums = np.bincount(b, weights=w)
    def center(x):
        return x - (np.bincount(b, weights=x*w)/sums)[b]
    phase = (t-60000)/p % 1
    raw = waves(phase,h)
    X = np.column_stack([center(q) for q in raw.T])
    y0 = center(y)
    c = np.linalg.lstsq(X/e[:,None],y0/e,rcond=None)[0]
    residual = y0-X@c
    chi = np.sum(w*residual**2)
    if template is None:
        return chi
    s = X@template
    H = (s*w)@s
    amp = (s*w)@y0/H
    month = np.floor((t-57000)/30).astype(int)
    m = len(np.unique(month))
    score = np.bincount(month, weights=s*w*(y0-amp*s))
    err = max(1/np.sqrt(H), np.linalg.norm(score)*np.sqrt(m/(m-1))/H)
    g = np.linspace(0,1,5000,endpoint=False)
    return dict(n=len(t),amp=amp,se=err,gain=amp**2*H,chi=chi,
                phase=g[np.argmin(waves(g)@c)],c=c,
                data=(phase,residual+raw@c,w,month))


def check(z,p):
    c = bands(*z,p,h=2)[1][1:]
    shape = c/np.linalg.norm(c[:2])
    with np.load(ARCHIVE, allow_pickle=False) as f:
        data = {k:select(f[k]) for k in IDS}
        print("Gaia 13 arcsec neighbour, ppt",at(*f["gaia13"],p)[:2])
        np.testing.assert_allclose(at(*f["gaia13"],p)[:2],[6.96,4.37],atol=.02)
    d = data["wd"]
    def amp(q):
        r = fit(q,p,shape)
        return [r["n"],r["amp"],r["se"]]
    print("ASAS-SN fixed template in mJy")
    for k,v in data.items():
        print(k,amp(v))
    primary = fit(d,p,shape)
    midpoint = (d.t.min()+d.t.max())/2
    first, last = [amp(q) for q in (d[d.t<midpoint],d[d.t>=midpoint])]
    after = amp(d[d.t>max(z[0])])
    print("First, last, strictly post-Gaia",first,last,after)
    assert first[1]>0 and last[1]>0 and primary["amp"]>3*primary["se"]
    assert after[0]==2926
    np.testing.assert_allclose([first[1],last[1],after[1],after[2],primary["se"]],
                               [.0408,.0410,.0410,.0041,.0035],atol=.0001)
    assert [len(data[k]) for k in IDS]==[3690,3714,3692,3674,3694,4428]
    np.testing.assert_allclose([amp(v)[1] for v in data.values()],
                               [.0412,.0062,.0202,-.0010,.0028,.0342],atol=.0001)
    for tag, expected in [("n13", [.0351,.0047]),("n16", [.0207,.0050])]:
        paired = d.merge(data[tag],on=["cam","img"],suffixes=("","_n"),validate="1:1")
        assert np.max(abs(paired.t-paired.t_n))*86400 < 1.
        paired["f"] -= paired.f_n
        paired["e"] = np.hypot(paired.e,paired.e_n)
        print("Target minus neighbour",tag,amp(paired))
        np.testing.assert_allclose(amp(paired)[1:], expected, atol=.0001)
    def period(q):
        return minimize_scalar(lambda v:fit(q,v),bounds=(8.895,8.910),
                               method="bounded",options={"xatol":1e-10}).x
    delete = [period(d[d.year!=s]) for s in d.year.unique()]
    jack = np.std(delete)*np.sqrt(len(delete)-1)
    rival = fit(d,10.89426,shape)
    metrics = [period(d),jack,primary["phase"],rival["chi"]-primary["chi"],
               primary["chi"]-fit(d,2*p,h=4)]
    print("P, season error, minimum, rival cost, odd harmonics",metrics)
    np.testing.assert_allclose(metrics[:3],[8.902564,.000878,.9234],atol=1.e-5)
    np.testing.assert_allclose(metrics[3:],[135.75,1.54],atol=.02)
    return primary,rival


def spectral_check(p):
    """Predict the ordering, not measured EWs, on two additional literature dates."""
    from astropy.time import Time
    from astropy.coordinates import SkyCoord, EarthLocation, AltAz, get_sun
    from astropy.utils import iers
    import astropy.units as u

    iers.conf.auto_download = False
    star = SkyCoord(124.67,-31.17,unit="deg")
    field, iron = control()

    def times(t, site):
        hor = AltAz(location=site,obstime=t)
        visible = (star.transform_to(hor).alt.deg>20) & (get_sun(t).transform_to(hor).alt.deg < -10)
        return (t.tdb+t.light_travel_time(star,location=site)).mjd[visible]

    ctio = EarthLocation.from_geodetic(-70.81,-30.17,2200)
    vlt = EarthLocation.from_geodetic(-70.40,-24.63,2635)
    for date,site in [("2008-02-23",ctio),("2017-10-23",vlt)]:
        jd = times(Time(date)+np.arange(0,24,.1)*u.hour,site)
        assert len(jd) > 20
        for per,h in [(p,1),(10.89426,1),(2*p,2)]:
            co = bands(*iron,per,h=h)[1]
            pred = co[0]+waves((jd-60000)/per,h)@co[1:]
            print("Kawka",date,per,"Fe model span",pred.min(),pred.max())
            if date=="2008-02-23":
                assert (pred.min()>5 if per==10.89426 else pred.max()<3.2)
            else:
                assert pred.min()>5

    nights = times(Time(["2027-01-28T05:00","2027-02-06T05:00"]),vlt)
    assert len(nights)==2
    for per in [p,2*p]:
        # One field wave, refit the seven spectra for each perturbed period.
        limits = []
        for trial in per*np.linspace(1-.001/p,1+.001/p,101):
            t,y,e = field
            X = np.column_stack([np.ones(len(t)),waves((t-60000)/trial,1)])/e[:,None]
            V = np.linalg.inv(X.T@X)
            Z = np.column_stack([np.ones(2),waves((nights-60000)/trial,1)])
            val = Z@(V@X.T@(y/e))
            err = np.sqrt(np.diag(Z@V@Z.T)*max(1,bands(*field,trial)[0]/4))
            limits.append([val-2*err,val+2*err])
        lo, hi = np.min(limits,axis=0)[0], np.max(limits,axis=0)[1]
        print("Two polarimetry dates, kG",per,lo,hi)
        assert lo[1]>0 and (lo[0]>0 if per==p else hi[0]<0)


if __name__ == "__main__":
    rebuild()
