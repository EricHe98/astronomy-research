"""Single-frequency prediction at two fixed clocks from a different longitude."""
from astropy.coordinates import EarthLocation,SkyCoord
from astropy.time import Time
from astropy.utils import iers
import astropy.units as u
from census import CACHE,pd,np,save
from cutouts import read

# Siding Spring. A 2 km location error would cost less than 7 microseconds.
SITE=EarthLocation.from_geodetic(149.066*u.deg,-31.273*u.deg,1165*u.m)
iers.conf.auto_download=False


def prepare(x,a):
    # TAP_SCHEMA.columns identifies date as exposure start MJD, exp_time in s.
    x=x.copy()
    assert x.image_id.is_unique and x.date.between(55000,62000).all()
    utc=Time(x.date.to_numpy()+x.exp_time.to_numpy()/172800.,format="mjd",scale="utc",location=SITE)
    star=SkyCoord(a.ra*u.deg,a.dec*u.deg)
    x["bjd"]=(utc.tdb+utc.light_travel_time(star)).jd
    x["ogle"]=a.ogle
    x["good"]=x["flags"].between(0,3)&x.nimaflags.eq(0)&x.e_mag_psf.gt(0)&x.e_mag_psf.lt(.10)
    x["good"] &= np.isfinite(x[["bjd","mag_psf","e_mag_psf"]]).all(axis=1)
    x["used"]=x.good&(x.groupby("filter").good.transform("sum")>=3)
    return x


def contrast(x,first,second):
    bands=pd.get_dummies(x["filter"],dtype=float).to_numpy()
    t=x.bjd.to_numpy()-2457000.
    mag=x.mag_psf.to_numpy()
    out=dict(n=len(t),nights=x.night_mjd.nunique(),bands="".join(sorted(x["filter"].unique())))
    for name,f in [("flat",0.),("A",2/first),("B",2/second)]:
        r=2*np.pi*f*t
        design=np.column_stack((bands,np.cos(r),np.sin(r))) if f else bands
        beta,_,rank,_=np.linalg.lstsq(design,mag,rcond=None)
        assert rank==design.shape[1] and rank<len(t)
        error=mag-design @ beta
        out[name]=error @ error
        if f:
            out[name+"_amp"]=np.linalg.norm(beta[-2:])
    out["winner"]="A" if out["A"]<out["B"] else "B" if out["B"]<out["A"] else "tie"
    out["fraction"]=1-min(out["A"],out["B"])/max(out["A"],out["B"])
    out["flat_fraction"]=1-min(out["A"],out["B"])/out["flat"]
    return out


def main():
    raw=pd.read_csv(CACHE/"smss_epochs.csv")
    k=read("skymapper_coverage").query("offset<0.4 and ngood>=20")
    data,tests,decisions=[],[],[]
    for a in k.merge(read("season_roster"),on=["ogle","source_id"],validate="one_to_one").itertuples():
        full=prepare(raw[raw.object_id.eq(a.object_id)],a)
        data.append(full)
        x=full[full.used]
        result=contrast(x,a.first,a.second)
        subsets=[]
        for night in sorted(x.night_mjd.unique()):
            r=contrast(x[x.night_mjd.ne(night)],a.first,a.second)
            subsets.append(dict(ogle=a.ogle,excluded=night,**r))
        tests.extend(subsets)
        same=all(r["winner"]==result["winner"] for r in subsets)
        passes=(len(x)>=12 and result["nights"]>=4 and same and
                min(result["fraction"],result["flat_fraction"])>=.25)
        decisions.append(dict(ogle=a.ogle,**result,total=len(full),flagged=(~full.good).sum(),
                              sparse=(full.good&~full.used).sum(),consistent=same,
                              least_gain=min(r["fraction"] for r in subsets),passes=passes))
    assert sum(len(d) for d in data)==len(raw) and len(decisions)==2
    save(pd.concat(data,ignore_index=True),"australia_epochs")
    save(pd.DataFrame(tests),"australia_deletions")
    save(pd.DataFrame(decisions),"australia_results")
    print(pd.DataFrame(decisions).round(4).to_string(index=False))


if __name__=="__main__":
    main()
