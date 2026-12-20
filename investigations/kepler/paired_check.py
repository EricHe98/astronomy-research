"""Two-source matched-filter and displaced-window tests for the Kepler-132 case."""
import argparse
import json
from difference import np, least_squares, events, load, OUT, save, HALVES

PHASES = np.linspace(.09,.91,64)
TARGET = 284
WINDOWS = dict(primary=((.4,.8,2.),False),narrow=((.32,.75,1.6),False),
               wide=((.48,.90,2.5),False),uncorrected=((.4,.8,2.),True))


def components(block,vector,ratio):
    """Anchor the two PRFs in the time-average image. Assume a light ratio for this check."""
    pattern = block["pattern"]
    def stars(p):
        return pattern(np.array([p,p+vector]))
    def res(pars):
        a,b = stars(pars[:2])
        return (a+b*ratio)/(1+ratio)*pars[2]*1e6+(pars[3]-block["mean"])/block["sigma"]
    p = least_squares(res,np.r_[-vector*ratio/(1+ratio),1.,0.],
                      bounds=([-1.5,-1.5,.5,-np.inf],[1.5,1.5,1.5,np.inf]))
    assert p.success
    ab = stars(p.x[:2])
    unit = ab/np.linalg.norm(ab,axis=1)[:,None]
    axis = unit[1]-unit[0]
    axis /= np.linalg.norm(axis)
    return dict(templates=ab,axis=axis,anchor=p.x[:2].tolist(),projection=ab@axis)


def test(blocks,predictions,index,phase=0,method="primary",screen=True):
    window,raw = WINDOWS[method]
    table = []
    excluded = []
    for block,pred in zip(blocks,predictions):
        v,w,ids = events(block,index,phase=phase,window=window,raw=raw)
        if screen and len(w):
            # The same subspace contains both host hypotheses. A veto in
            # its orthogonal complement cannot select a preferred sign.
            mat = pred["templates"].T
            residual = v.T-mat@np.linalg.lstsq(mat,v.T,rcond=None)[0]
            rms = np.sqrt(w*np.sum(residual**2,axis=0)/(len(mat)-2))
            excluded.extend([block["refs"]["q"],idx,float(s)] for idx,s in zip(ids,rms) if s>4.)
            v,w = v[rms<=4.],w[rms<=4.]
        if not len(w):
            continue
        z = v@pred["axis"]
        table.append(dict(q=block["refs"]["q"],season=block["refs"]["season"],n=len(w),
                          score=float(w@z),weight=w.sum(),model=pred["projection"]*w.sum()))
    den = np.sqrt(sum(r["weight"] for r in table))
    result = sum(r["score"] for r in table)/den
    # Each template is normalized per ppm. Injection is linear at this stage:
    # a box-shaped loss over all 'on' samples, zero on both sidebands.
    depth = float(blocks[0]["ephemeris"][index]["koi_depth"])*.9
    model = sum(r["model"] for r in table)*depth/den
    def sub(rows):
        return sum(r["score"] for r in rows)/np.sqrt(sum(r["weight"] for r in rows))
    return dict(score=result,expected=model.tolist(),depth=depth,events=sum(r["n"] for r in table),excluded=excluded,
                season={s:sub([r for r in table if r["season"]==s]) for s in sorted({r["season"] for r in table})},
                leave_one_out={r["q"]:sub([z for z in table if z["q"]!=r["q"]]) for r in table})


def main(half):
    koi,vec,blocks = next(load(half,only=[TARGET]))
    stars = next(z for z in json.loads((OUT/"neighbors.json").read_text())["targets"] if z["koi"]==koi)
    mag = sorted(float(s["Gmag"]) for s in stars["gaia"])
    ratio = 10**(-.4*(mag[1]-mag[0]))
    ab = [components(b,vec,ratio) for b in blocks]
    result = dict(flux_ratio=ratio,anchors={b["refs"]["q"]:p["anchor"] for b,p in zip(blocks,ab)},
                  phases=PHASES.tolist(),signals={})
    for i in [1,2,3]:
        obs = {key:test(blocks,ab,i,method=key) for key in WINDOWS}
        obs["unscreened"] = test(blocks,ab,i,screen=False)
        null = [test(blocks,ab,i,phase=phase) for phase in PHASES]
        unscreened = [test(blocks,ab,i,phase=phase,screen=False)["score"] for phase in PHASES]
        noise = np.array([r["score"] for r in null])
        inj = noise[:,None]+np.array([r["expected"] for r in null])
        good = np.sum(inj*np.array([-1,1])>0,axis=0)
        check = dict(observed=obs,displaced=noise.tolist(),injected=inj.tolist(),
                     unscreened=unscreened,excluded=[r["excluded"] for r in null],
                     injected_correct=good.tolist(),null_sd=float(np.std(noise,ddof=1)),
                     null_mean=float(noise.mean()),null_range=[noise.min(),noise.max()])
        result["signals"][i] = check
        print(i,"scores",np.round([z["score"] for z in obs.values()],2),
              "expect",np.round(obs["primary"]["expected"],2),"null mean,sd,range",
              np.round([noise.mean(),noise.std(ddof=1),noise.min(),noise.max()],2),
              "injected",good,"roll",np.round(list(obs["primary"]["season"].values()),2))
    for f in [.5,.9]:
        pred = [components(b,vec,f) for b in blocks]
        result[str(f)] = [test(blocks,pred,i)["score"] for i in (1,2,3)]
    save(OUT/f"paired_{half}.json",result)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("half",choices=HALVES)
    main(parser.parse_args().half)
