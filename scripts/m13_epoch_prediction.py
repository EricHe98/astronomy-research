"""Test the October waveform on November and compare out-of-visit harmonic predictions."""
import json
import itertools
import numpy as np
from m13_reduce import ROOT,orbit,PERIOD
from m13_orbit import independent_columns
from m13_validation import load


def remove(x,z):
    q=np.linalg.qr(independent_columns(z))[0]
    return x-q@(q.T@x)


def main():
    a,ms,z,g,cs=load('G','11');y=a['flux'][0];good=np.isfinite(y)
    y,z,g,cs=y[good],z[good],g[good],cs[good]
    oct_fit=json.loads((ROOT/'evidence/m13_G_10_fit.json').read_text())['primary']
    nov_fit=json.loads((ROOT/'evidence/m13_G_11_fit.json').read_text())['primary']
    predicted=cs@np.array([oct_fit['cos'],oct_fit['sin']]);h=remove(predicted,z);yr=remove(y,z)
    ratio=(h@yr)/(h@h);res=yr-ratio*h
    scores=np.array([h[g==j]@res[g==j]/(h@h) for j in np.unique(g)])
    se=np.sqrt(scores@scores*len(scores)/(len(scores)-1)*(len(y)-1)/(len(y)-z.shape[1]-1))
    # Nuisance coefficients are fitted independently within each visit. Only
    # the periodic waveform is transferred to the held-out visit.
    visits=[]
    harm=orbit(ms,period=PERIOD/2)[good]
    local_nuis=a['nuis'][good,:5]
    for j in np.unique(g):
        mask=g==j; nuis=local_nuis[mask]; X=np.column_stack([cs[mask],harm[mask]])
        visits.append((remove(y[mask],nuis),remove(X,nuis)))
    cv={}
    for label,cols in [('fundamental',[0,1]),('twice_orbital',[2,3]),('both',[0,1,2,3])]:
        improvements=[]
        for i,(testy,testx) in enumerate(visits):
            tx=np.vstack([v[1][:,cols] for j,v in enumerate(visits) if j!=i]);ty=np.hstack([v[0] for j,v in enumerate(visits) if j!=i]);b=np.linalg.lstsq(tx,ty,rcond=None)[0]
            error=testy-testx[:,cols]@b
            improvements.append(float(testy@testy-error@error))
        cv[label]=dict(sse_improvement=sum(improvements),per_visit_improvement=improvements)
    dphase=((nov_fit['phase']-oct_fit['phase']+.5)%1)-.5
    # Invert the same visit-score sign test, profiling the free cosine and
    # the frozen nuisance terms. The interval resolution is 0.00025 µJy.
    null_design=np.column_stack([z,cs[:,0]])
    hfixed=remove(-cs[:,1],null_design);yfixed=remove(y,null_design)
    intercept=np.array([hfixed[g==j]@yfixed[g==j] for j in np.unique(g)])
    slope=np.array([hfixed[g==j]@hfixed[g==j] for j in np.unique(g)])
    signs=np.array(list(itertools.product((-1,1),repeat=len(slope))))
    trials=np.arange(-.5,.5001,.00025);score=intercept[:,None]-slope[:,None]*trials
    pvals=np.mean(abs(signs@score)>=abs(score.sum(axis=0))-1e-12,axis=0)
    accepted=trials[pvals>=.05]
    out=dict(october_template_scale_on_november=float(ratio),scale_se_november_only=float(se),
             heating_uJy_visit_score_95pct_grid=[float(accepted.min()),float(accepted.max())],
             phase_change_cycles=dphase,phase_change_stat_se_cycles=float(np.hypot(nov_fit['se_phase'],oct_fit['se_phase'])),
             unconstrained_amplitude_ratio=nov_fit['amp']/oct_fit['amp'],
             held_out_visit_predictive_sse_improvement=cv)
    (ROOT/'evidence/m13_epoch_prediction.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))


if __name__=='__main__':main()
