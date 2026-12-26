"""Forecast a monochromatic brightness-ratio test, without using new flux measurements."""
from scipy.optimize import brentq
import numpy as np
import pandas as pd
from metadata import HERE,save

WAVE={"g":.48,"r":.62,"i":.76,"F158":1.58,"W1":3.35,"W2":4.60}


def contrast(t,q,w):
    # Uniform projected disks. Luminous area and a constant flux contribution cancel.
    x=14387.77/(w*t)
    b=np.expm1(x)/np.expm1(x/q)
    return (1-b)/(1+b)


def invert(t,a,w=.64):
    return brentq(lambda q:contrast(t,q,w)-a,.20,2.5)


def main():
    s=pd.read_csv(HERE/"priors.csv")
    s=s[s.group.isin(["unequal","similar","intermediate"])].copy()
    q=np.array([invert(t,a) for t,a in zip(s.Teff,s.A)])
    f=s[["KIC","group","Teff","T2/T1","A"]].copy()
    f["uniform_q"]=q
    for k,w in WAVE.items():
        f["Kp_to_"+k]=contrast(s.Teff,q,w)
        f["fit_to_"+k]=contrast(s.Teff,s["T2/T1"],w)
    for k in ("Kp","fit"):
        f[k+"_change"]=f[k+"_to_r"]-f[k+"_to_W1"]
    save(f,"predictions")
    print(f.groupby("group")[["Teff","A","T2/T1","uniform_q","Kp_to_r","Kp_to_F158","Kp_to_W1","Kp_change","fit_change"]].median().round(4).to_string())
    print(f[f.KIC==9654476].round(4).to_string(index=False))


if __name__=="__main__":
    main()
