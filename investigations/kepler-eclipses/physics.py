"""Translate a two-colour observable into a conditional, uniform-surface temperature scale."""
import itertools
import numpy as np
from scipy.optimize import brentq
import pandas as pd
from basics import read,save
from predictions import contrast


def log_ratio(t,q,w):
    # log B(lambda,T1)/B(lambda,T2), wavelength in micrometres.
    x=14387.77/(w*t)
    return np.log(np.expm1(x/q))-np.log(np.expm1(x))


def temperature(ar,aw,t,r=.62,w=3.35):
    # A common grey factor in D1/D2 cancels between bands. Chromatic effects survive.
    measured=2*(np.arctanh(ar)-np.arctanh(aw))
    model=lambda q:log_ratio(t,q,r)-log_ratio(t,q,w)-measured
    if model(.35)*model(2.)>0:
        return np.nan
    return brentq(model,.35,2.)


def scale(t,q,aw,wl):
    shift=log_ratio(t,q,wl)-log_ratio(t,q,3.35)
    return np.tanh(np.arctanh(aw)+.5*shift)


def table():
    p=read("pairs").merge(read("sources")[["KIC","Source","Plx","e_Plx","Gmag","BP-RP"]],
                             on="KIC",validate="one_to_one")
    x=read("priors")[["KIC","Flag","Teff","T2/T1","T2/T1-16","T2/T1-84","A","Kpmag","RMS"]]
    p=p.merge(x,on="KIC",how="left")
    p=p.rename(columns={"T2/T1":"prior_ratio","A":"kepler_A"})
    s=read("infrared")
    p=p.merge(s[(s.band=="w1")&(s.kind=="neo")][["KIC","median_mag"]],on="KIC").copy()
    p["hours"]=24*p.per
    p["pc"]=np.where((p.Plx>5*p.e_Plx)&(p.RUWE<1.4),1000/p.Plx,np.nan)
    p["e_pc"]=p.pc*p.e_Plx/p.Plx
    p["absolute_G_no_dust_correction"]=p.Gmag-5*np.log10(p.pc/10)
    for j,a in p[p.included].iterrows():
        t=a.Teff
        q=temperature(a.r_A,a.w1_A,t)
        p.loc[j,"colour_q"]=q
        p.loc[j,"delta_K"]=t*(1-q)
        for w,band in [(.48,"g"),(.76,"i"),(4.6,"w2")]:
            p.loc[j,"pred_"+band]=scale(t,q,a.w1_A,w)
        p.loc[j,"prior_change"]=contrast(t,a.prior_ratio,.62)-contrast(t,a.prior_ratio,3.35)
        p.loc[j,"prior_grey_r"]=scale(t,a.prior_ratio,a.w1_A,.62)
        p.loc[j,"grey"]=np.exp(2*np.arctanh(a.w1_A)-log_ratio(t,q,3.35))
        grid=[tt*(1-temperature(rr,ww,tt,r,w)) for tt,r,w,(rr,ww) in itertools.product(
            (t-500,t,t+500),(.60,.62,.65),(3.2,3.35,3.5),[(a.r_A,a.w1_A),(a.r_a4,a.w1_a4),
            (a.r_a8,a.w1_a8),(a.r_abin,a.w1_abin),(a.r_A,a.plus),(a.r_A,a.minus)]) if abs(rr)<.95 and abs(ww)<.95]
        p.loc[j,"model_low_K"]=np.nanmin(grid)
        p.loc[j,"model_high_K"]=np.nanmax(grid)
    cols=["KIC","group","included","Source","Flag","hours","Gmag","BP-RP","Plx","e_Plx","RUWE","pc","e_pc",
          "absolute_G_no_dust_correction","median_mag","Kpmag","kepler_A","Teff","prior_ratio","T2/T1-16",
          "T2/T1-84","RMS","prior_change","prior_grey_r","r_A","w1_A","grey","colour_q","delta_K","model_low_K",
          "model_high_K","g_A","pred_g","i_A","pred_i","w2_A","pred_w2"]
    save(p[cols],"physical")
    print(p[p.included].groupby("group")[["hours","Gmag","pc","Teff","colour_q","delta_K","model_low_K","model_high_K","prior_change","prior_grey_r","r_A"]].median().round(3).to_string())


if __name__=="__main__":
    table()
