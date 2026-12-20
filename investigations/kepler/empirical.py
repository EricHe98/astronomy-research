"""Estimate the direction of lost light with local response measured from spacecraft motion."""
from difference import np, load, events, OUT, save
from paired_check import PHASES


def basis(b):
    # Motion gradients from out-of-transit data alone. East/north are in arcseconds.
    g = np.linalg.inv(b["transform"]).T@b["beta"]
    mat = np.vstack([b["mean"],g])/(b["sigma"]*1e6)
    return mat


def linear_fit(cache,skip_q=None,skip_roll=None,parity=None):
    lhs = np.zeros((3,3))
    rhs = np.zeros(3)
    for q,roll,ids,w,y,x in cache:
        if q==skip_q or roll==skip_roll:
            continue
        keep = np.ones(len(ids),bool) if parity is None else np.array(ids)%2==parity
        lhs += (x@x.T)*w[keep].sum()
        rhs += x@(w[keep]@y[keep])
    return np.linalg.solve(lhs,rhs)


def analysis(blocks,i,phase=0.,window=(.4,.8,2.),shift=0.):
    pool = []
    for b in blocks:
        e = b["ephemeris"][i]
        timing = shift/(1440*float(e["koi_period"]))
        if timing:
            # Shift the target window only. Keep every other planet mask.
            saved = b["ephemeris"][i]
            b["ephemeris"][i] = saved | {"koi_time0bk":float(saved["koi_time0bk"])+shift/1440}
        y,w,ids = events(b,i,phase=phase,window=window)
        if timing:
            b["ephemeris"][i] = saved
        if not len(w):
            continue
        x = basis(b)
        resid = y.T-x.T@np.linalg.lstsq(x.T,y.T,rcond=None)[0]
        keep = np.sqrt(w*np.sum(resid**2,axis=0)/(len(x.T)-3))<=4
        pool.append((b["refs"]["q"],b["refs"]["season"],np.array(ids)[keep],w[keep],y[keep],x))
    return pool


def summary(blocks,vec,i):
    east,north = vec/np.linalg.norm(vec)
    proj = np.array([[east,north],[-north,east]])
    def position(result):
        return (proj@result[1:]/result[0]).tolist()
    pool = analysis(blocks,i)
    measured = linear_fit(pool)
    off = [linear_fit(analysis(blocks,i,phase=p)) for p in PHASES]
    null = np.array(off)
    # Noise propagation retaining depth–position covariance. No division by a null depth.
    perturbation = (null[:,1:] - null[:,:1]*(measured[1:]/measured[0]))@proj.T/measured[0]
    return dict(events=int(sum(len(row[2]) for row in pool)),depth=measured[0],projected=position(measured),
                displaced_scatter=perturbation.std(0,ddof=1).tolist(),
                shifted={m:position(linear_fit(analysis(blocks,i,shift=m))) for m in [-15,15]},
                odd_even=[position(linear_fit(pool,parity=j)) for j in (0,1)],
                leave_roll={s:position(linear_fit(pool,skip_roll=s)) for s in sorted({r[1] for r in pool})},
                leave_q={q:position(linear_fit(pool,skip_q=q)) for q in sorted({r[0] for r in pool})},
                displaced=null.tolist())


def main():
    _,vector,early = next(load("early",only=[284]))
    _,_,late = next(load("late",only=[284]))
    output = {}
    for label,blocks in (("early",early),("late",late),("all",early+late)):
        output[label] = {}
        for i in (1,2,3):
            v = summary(blocks,vector,i)
            print(label,i,round(v["depth"],1),np.round(v["projected"],3),
                  np.round(v["displaced_scatter"],3),"no roll",np.round([z[0] for z in v["leave_roll"].values()],2),
                  "parity",np.round([z[0] for z in v["odd_even"]],2),flush=True)
            output[label][i] = v
    save(OUT/"empirical.json",output)


if __name__=="__main__":
    main()
