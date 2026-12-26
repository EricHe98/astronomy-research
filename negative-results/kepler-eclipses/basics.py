"""Data-independent operations shared by the optical and infrared reductions."""
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.time import Time
from astropy.coordinates import SkyCoord,get_body_barycentric
import astropy.units as u
from metadata import HERE, C,save


def read(key):
    return pd.read_csv(HERE/(key+".csv"),dtype={"Source":str,"oid":str})


def sample():
    s=read("priors")
    s=s[s.group.isin(["unequal","similar","intermediate"])]
    k=read("kepler_priors")
    b=read("metadata")
    k=k[k.KIC.isin(b.KIC)&~k.KIC.isin(s.KIC)].copy()
    k["group"]="field"
    cols=["KIC","group","per","epoch","per_err","epoch_err","sep","pdepth","sdepth"]
    return pd.concat([s[cols],k[cols]]).merge(read("sources"),on="KIC").sort_values("KIC")


def bjd(mjd,ra,dec):
    # Geocentre is within ~0.03 s of either ground or low Earth orbit.
    date=Time(np.asarray(mjd),format="mjd",scale="utc")
    sky=SkyCoord(ra,dec,unit="deg")
    return date.tdb.jd+get_body_barycentric("earth",date).dot(sky.cartesian).to_value(u.au)*499.004784/86400


def centered(x):
    return (x+.5)%1-.5


def basis(p,n=6):
    w=2*np.pi*np.asarray(p)[:,None]*np.arange(1,n+1)
    return np.column_stack((np.cos(w),np.sin(w)))


def mad(x):
    return 1.4826*np.median(abs(x-np.median(x)))


def measures(values):
    f1,f2,q1,q2=values
    baseline=(q1+q2)/2
    d1,d2=1-f1/baseline,1-f2/baseline
    return dict(d1=d1,d2=d2,A=(d1-d2)/(d1+d2),odd=(q1-q2)/baseline)


QUAD=np.array([0.,.5,.25,.75])
