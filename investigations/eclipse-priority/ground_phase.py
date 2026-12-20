"""Test two fixed clocks on OGLE observations without fitting an orbit.

Do not run on the ground surveys until both sets of Gaia scores are frozen.
No light curve from a second telescope shares a template with the Gaia fit.
"""
import numpy as np
from scipy.spatial import cKDTree

ANCHOR=2451726.5  # 1 July 2000, start of observing year 0
SCALES=(("one",1.),("half",.5),("twice",2.))
COLUMNS=["flat"]+[fam+"_"+name for fam in ("gaia","ogle") for name,factor in SCALES]


def predict(x,y,z):
    """Use circular distance on a unit interval. Break equal-distance ties by time."""
    tree=cKDTree(x[:,None],boxsize=1.)
    distance,ix=tree.query(z[:,None],k=6,workers=1)
    tied=np.flatnonzero(distance[:,4]==distance[:,5])
    for i in tied:
        delta=abs(x-z[i])
        ix[i,:5]=np.argsort(np.minimum(delta,1.-delta),kind="stable")[:5]
    return np.median(y[ix[:,:5]],axis=1)


def choice(values):
    """Compare equally flexible clock families at each fixed period."""
    loss=np.asarray(values)
    assert loss.shape==(7,)
    gaia=loss[1:4]
    ogle=loss[4:]
    a,b=gaia.min(),ogle.min()
    flat=loss[0]
    winner="unresolved"
    if a+1.e-12<min(b,flat):
        winner="gaia"
    if b+1.e-12<min(a,flat):
        winner="ogle"
    return dict(winner=winner,gain=a-b,gaia_min=a,ogle_min=b,
                gaia_scale=SCALES[gaia.argmin()][1],ogle_scale=SCALES[ogle.argmin()][1],
                direct_gain=gaia[0]-ogle[0],gaia_flat=flat-a,ogle_flat=flat-b)


def score_series(t,y,error,p3,ground):
    """Return an inventory for every series and errors for every withheld year."""
    order=np.argsort(t,kind="stable")
    valid=np.isfinite(t)&np.isfinite(y)&np.isfinite(error)&(error>0)
    kept=order[valid[order]]
    t,y=t[kept],y[kept]
    year=np.floor((t-ANCHOR)/365.25).astype(int)
    labels,counts=np.unique(year,return_counts=True)
    row=dict(observations=len(error),valid=len(y),years=len(labels),
             first=t[0] if len(t) else np.nan,last=t[-1] if len(t) else np.nan,
             median_error=np.median(error[kept]) if len(t) else np.nan)
    if len(labels)<3 or len(y)-counts.max()<20:
        row["reason"]="sparse years" if len(labels)<3 else "small training sample"
        return row,[]
    if not (np.isfinite(p3) and p3>0 and np.isfinite(ground) and ground>0):
        row["reason"]="missing clock"
        return row,[]
    row["reason"]="measured"
    periods=np.array([p*scale for p in [p3,ground] for name,scale in SCALES])
    phi=((t[:,None]-ANCHOR)/periods[None,:])%1.
    losses=[]
    details=[]
    for j in labels:
        test=year==j
        training=~test
        actual=y[test]
        pred=[np.full(len(actual),np.median(y[training]))]
        for phase in phi.T:
            pred.append(predict(phase[training],y[training],phase[test]))
        losses.append(np.mean(abs(np.array(pred)-actual),axis=1))
        details.append(dict(year=j,n=len(actual),**dict(zip(COLUMNS,losses[-1]))))
    losses=np.array(losses)
    avg=losses.mean(axis=0)
    row.update(**dict(zip(COLUMNS,avg)),**choice(avg))
    for j,detail in enumerate(details):
        # Drop this year's predictions only. It can still help train other years.
        missing=choice((losses.sum(axis=0)-losses[j])/(len(labels)-1))
        detail.update(drop_winner=missing["winner"],drop_gain=missing["gain"])
    row["winner_always"]=all(d["drop_winner"]==row["winner"] for d in details)
    row["drop_low"]=min(d["drop_gain"] for d in details)
    row["drop_high"]=max(d["drop_gain"] for d in details)
    return row,details
