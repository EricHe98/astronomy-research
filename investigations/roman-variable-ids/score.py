"""Measure scheduled four-hour watches. No recentering or light-curve fitting."""
import argparse
from inputs import np,pd,read,save
from forecast import PHASES
from acquire import targets,EXTRA
from lightcurves import path,calibrated,med,REASONS
from ground import bands,KEYS,contrast


def load_series(visit,name):
    with np.load(path(visit,name)) as z:
        return dict(z)


def programme(visit):
    q = targets(visit)
    rows = []
    for name in PHASES:
        for s in q[q[name]].itertuples():
            rows.append(dict(visit=visit,ogle=s.ogle,phase=name,det=s.det,centre=getattr(s,name+"_hjd"),
                             P=s.P,I=s.I,optical_depth=s.depth1))
    out = pd.DataFrame(rows)
    assert len(out)==dict(early=70,late=410)[visit]
    return out


def mask_statistics(values, valid, sign):
    """Signed contrast measured relative to BOTH shoulders. Control-imposed floor."""
    raw = contrast(*values) if sign==1 else 1-np.maximum(values[0],values[2])/values[1]
    c = raw[valid & np.isfinite(raw)]
    centre = med(c)
    scatter = 1.4826*med(abs(c-centre))
    std = np.std(c,ddof=1) if len(c)>1 else np.nan
    amp = raw-centre
    threshold = max(.003,scatter)*5
    measurable = np.isfinite(amp) & (len(c)>=20)
    base = measurable & (amp>=threshold)
    return dict(raw=raw,corrected=amp,threshold=np.maximum(.03,threshold),bias=centre,
                mad=scatter,sd=std,n_control=len(c),usable=measurable,
                pass_2=base & (amp>=.02),pass_3=base & (amp>=.03),
                pass_5=base & (amp>=.05),pass_sd=base & (amp>=.03) & (amp>=5*std))


def cut(z,centre,only_listed=False):
    delta = (z["hjd"]-centre)*24
    use = abs(delta)<=2
    if only_listed:
        use &= z["listed"]
    t = delta[use]
    f,code,ncal = calibrated(z,use)
    masks = bands(t)
    coverage = np.array([int(m.sum()) for m in masks])
    n = np.array([np.isfinite(f[m]).sum(axis=0) for m in masks])
    enough = ((n>=10)&(n*2>=coverage[:,None])).all(axis=0)
    values = np.array([med(f[m],axis=0) for m in masks])
    values[:,~enough] = np.nan
    c = z["role"]=="control"
    down,up = [mask_statistics(values,c,sign) for sign in [1,-1]]
    return t,f,code,ncal,coverage,n,values,down,up


def summarize(s,z,only_listed=False):
    t,f,code,ncal,coverage,n,values,down,up = cut(z,s.centre,only_listed)
    inner = np.isin(z["role"],["target","near"])
    choices = np.flatnonzero(inner & (z["sep"]<=.5))
    target = np.flatnonzero(z["role"]=="target")
    assert np.array_equal(choices[:1],target)
    controls = z["role"]=="control"
    bright = choices[np.isfinite(z["reference"][choices]) & (z["reference"][choices]>0)]
    alt = int(bright[np.argmax(z["reference"][bright])]) if len(bright) else -1
    t0 = int(target[0]) if len(target) else -1
    detail = []
    for i in np.flatnonzero(inner):
        row = dict(visit=s.visit,ogle=s.ogle,phase=s.phase,det=s.det,row=int(z["row"][i]),
                   nearest=i==t0,brightest=i==alt,sep=z["sep"][i],ra=z["ra"][i],dec=z["dec"][i],
                   ref_flux=z["reference"][i],ref_code=z["reference_code"][i],exposures=len(t))
        for k,label in enumerate(KEYS):
            row[label+"_n"] = n[k,i]
            row[label] = values[k,i]
        for j,label in enumerate(REASONS):
            row[label+"_frames"] = int((code[:,i]==j).sum())
        for name,value in down.items():
            row[name] = value[i] if np.ndim(value) else value
        row["reversed"] = up["pass_3"][i]
        detail.append(row)
    def passes(i,criterion="pass_3"):
        return bool(i>=0 and down[criterion][i])
    def pick(a):
        return a[t0] if t0>=0 else np.nan
    status = "pass"
    if t0<0:
        status = "no reference"
    elif not np.isfinite(down["raw"][t0]):
        status = "coverage"
    elif down["n_control"]<20:
        status = "controls"
    elif not down["pass_3"][t0]:
        status = "below cut"
    row = {k:getattr(s,k) for k in ("visit","ogle","phase","det","centre","P","I","optical_depth")}
    row.update(dict(n_frames=len(t),available_before=coverage[0],available_centre=coverage[1],
                    available_after=coverage[2],candidates=len(choices),position=pick(z["row"]),
                    sep=pick(z["sep"]),status=status,drop=pick(down["corrected"]),raw=pick(down["raw"]),
                    threshold=down["threshold"],field_mad=down["mad"],field_sd=down["sd"],
                    n_controls=down["n_control"],control_hits=int(down["pass_3"][controls].sum()),
                    reverse_controls=int(up["pass_3"][controls].sum()),hit=passes(t0),
                    bright_hit=passes(alt),near_03=passes(t0) and z["sep"][t0]<=.3,
                    any_hit=bool(down["pass_3"][choices].any()),
                    reverse_hit=bool(t0>=0 and up["pass_3"][t0]),cut2=passes(t0,"pass_2"),
                    cut5=passes(t0,"pass_5"),sd_hit=passes(t0,"pass_sd")))
    assert row["hit"]==(status=="pass")
    return row,detail


def main(visit,ready):
    items = programme(visit)
    q,details = [],[]
    for s in items.itertuples():
        if ready and not path(visit,s.ogle).exists():
            continue
        z = load_series(visit,s.ogle)
        result,d = summarize(s,z)
        listed = summarize(s,z,True)[0] if visit=="late" else result
        result.update(listed_hit=listed["hit"],listed_status=listed["status"],listed_frames=listed["n_frames"])
        q.append(result)
        details.extend(d)
    x,y = pd.DataFrame(q),pd.DataFrame(details)
    if len(q)==len(items) and not ready:
        save(x,"direct_"+visit)
        save(y,"neighbours_"+visit)
    if len(q):
        print(visit,len(q),"watches,",len(details),"neighbours")
        print(pd.crosstab(x.phase,x.status))
        print(x.groupby("phase")[["hit","bright_hit","any_hit","reverse_hit","n_controls","control_hits"]].sum())
    else:
        print("No complete fields")


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("visit",choices=["early","late"])
    p.add_argument("--ready",action="store_true")
    a = p.parse_args()
    main(a.visit,a.ready)
