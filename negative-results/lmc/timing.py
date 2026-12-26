"""Estimate yearly eclipse displacements in OGLE I before opening Roman visits."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"

import numpy as np
from scipy.optimize import least_squares
from optical import CACHE,sample,save


def design(x,h):
    a = 2*np.pi*x[:,None]*np.arange(1,h+1)
    return np.column_stack([np.ones(len(x)),np.cos(a),np.sin(a)])


def template(x,mag,sig,h):
    mat = design(x,h)
    w = 1/sig
    for k in range(5):
        beta = np.linalg.lstsq(w[:,None]*mat,w*mag,rcond=None)[0]
        resid = (mag-mat@beta)/sig
        w = 1/sig/np.sqrt(1+(resid/3.)**2)
    return beta


def shape(phase,beta):
    return design(phase,(len(beta)-1)//2)@beta


def season_fit(t,x,m,s,beta):
    # Positive delays mean the measured minimum occurs later than predicted.
    def resid(p):
        return (p[0]+p[1]*shape(x-p[2],beta)-m)/s
    fit = least_squares(resid,[0,1,0],bounds=([-1,.01,-.09],[1,4,.09]),loss="soft_l1",f_scale=2.5)
    z = fit.fun
    if not fit.success or fit.x[1]<.15 or abs(fit.x[2])>.08:
        return None
    # Robust sandwich errors clustered by observing night.
    night,ix = np.unique(np.floor(t),return_inverse=True)
    if len(night)<10:
        return None
    raw = np.column_stack([(resid(fit.x+j)-resid(fit.x-j))/(2e-6) for j in np.eye(3)*1e-6])
    weight = (1+(z/2.5)**2)**-.5
    bread = np.linalg.pinv(raw.T@((weight**3)[:,None]*raw))
    score = np.zeros((len(night),3))
    np.add.at(score,ix,raw*(weight*z)[:,None])
    cov = bread@score.T@score@bread
    sd = np.maximum(np.sqrt(np.maximum(np.diag(cov),0)),np.sqrt(np.maximum(np.diag(bread),0)))
    if sd[2]>.025:
        return None
    return dict(hjd=float(np.median(t)),n=len(t),nights=len(night),phase=fit.x[2],err=np.hypot(sd[2],.0005),
                scale=fit.x[1],scale_err=sd[1])


def fit_clock(rows,degree):
    # Ascending powers of Julian years relative to HJD 2460000.
    t = np.array([z["hjd"] for z in rows])
    a = np.vander((t-2460000.)/365.25,degree+1,increasing=True)
    y = np.array([z["phase"] for z in rows])
    sd = np.array([z["err"] for z in rows])
    w = a/sd[:,None]
    beta = np.linalg.lstsq(w,y/sd,rcond=None)[0]
    chi = np.sum(((y-a@beta)/sd)**2)
    cov = np.linalg.inv(w.T@w)*max(1.,chi/(len(rows)-len(beta)))
    p = ((2461370.-2460000.)/365.25)**np.arange(degree+1)
    return dict(beta=beta.tolist(),sd=np.sqrt(np.diag(cov)).tolist(),chi=chi,
                predict=p@beta,predict_sd=np.sqrt(p@cov@p),z=beta[-1]/np.sqrt(cov[-1,-1]))


def fit(row,h):
    t,m,s = np.loadtxt(CACHE/"I"/(row["id"]+".dat")).T
    keep = np.isfinite(t+m+s)&(s>0)&(s<.5)&(abs(m-row["I"])<2.5)
    t,m,s = t[keep],m[keep]-row["I"],np.hypot(s[keep],.012)
    if len(t)<250:
        return dict(n=len(t),seasons=[])
    x = ((t-row["hjd"])/row["period"]+.5)%1-.5
    beta = template(x,m,s,h)
    grid = np.linspace(-.1,.1,1001)
    center = grid[np.argmax(shape(grid,beta))]
    labels = np.floor((t-2455000)/365.25)
    rows = []
    for label in np.unique(labels):
        mask = labels==label
        if mask.sum()<70:
            continue
        result = season_fit(t[mask],x[mask],m[mask],s[mask],beta)
        if result:
            rows.append(result)
    out = dict(n=len(t),seasons=rows,template=beta.tolist(),minimum=center)
    if len(rows)>=8:
        out["linear"] = fit_clock(rows,1)
        out["quadratic"] = fit_clock(rows,2)
        zz = [fit_clock(rows[:i]+rows[i+1:],2)["z"] for i in range(len(rows))]
        out["delete_z"] = [min(zz),max(zz)]
    return out


if __name__=="__main__":
    data = {}
    for z in sample():
        a,b = fit(z,10),fit(z,7)
        data[z["id"]] = dict(main=a,alternative=b)
        if "linear" in a:
            print(z["id"][-5:],len(a["seasons"]),np.round([a["minimum"],a["linear"]["predict"],
                  a["linear"]["predict_sd"],a["quadratic"]["predict"]],4),
                  round(a["quadratic"]["z"],2),round(b.get("quadratic",{}).get("z",0),2))
    save("timing.json",data)
