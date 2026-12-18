"""Fixed-radio-period fits and temporally clustered errors for Roman F146 photometry."""
import argparse
import itertools
import json
from pathlib import Path

import numpy as np
from scipy import linalg

from m13_reduce import ROOT,PERIOD,T0,orbit


def independent_columns(x):
    _,r,piv=linalg.qr(x,pivoting=True,mode='economic')
    diag=abs(np.diag(r))
    rank=(diag>diag.max()*1e-8).sum()
    return x[:,np.sort(piv[:rank])]


def design(metas,nuis,month):
    t=np.array([m['bmjd_tdb'] for m in metas]); t-=t.min()
    if month=='11':
        keys=np.array([m['dataset'].split('_')[0] for m in metas])
        ids,group=np.unique(keys,return_inverse=True)
        # Different visits can have independent zero points.
        nuis=np.column_stack([nuis,*[(group==j) for j in range(1,len(ids))]])
    else:
        group=np.floor(t*24).astype(int)
    return independent_columns(nuis),group


def fit(y,z,cs,group):
    good=np.isfinite(y)
    if good.sum() < max(18,z.shape[1]+6) or good.mean()<.65:
        return None
    y=y[good]; z=independent_columns(z[good]); cs=cs[good]; group=group[good]
    qr=np.linalg.qr(z)[0]
    h=cs-qr@(qr.T@cs)
    yr=y-qr@(qr.T@y)
    pinv=np.linalg.pinv(h)
    coeff=pinv@yr
    resid=yr-h@coeff
    groups=np.unique(group)
    if len(groups)<3:
        return None
    score=np.stack([pinv[:,group==g]@resid[group==g] for g in groups])
    cov=score.T@score*len(groups)/(len(groups)-1)*(len(y)-1)/(len(y)-z.shape[1]-2)
    amp=np.linalg.norm(coeff)
    phase=np.arctan2(coeff[1],coeff[0])/(2*np.pi)%1
    sigma=np.sqrt(np.maximum(np.diag(cov),0))
    return dict(cos=float(coeff[0]),sin=float(coeff[1]),amp=float(amp),phase=float(phase),
                heating=float(-coeff[1]),se_heating=float(sigma[1]),
                se_amp=float(np.sqrt(coeff@cov@coeff)/amp),
                se_phase=float(np.sqrt(np.array([-coeff[1],coeff[0]])@cov@np.array([-coeff[1],coeff[0]]))/(2*np.pi*amp**2)),
                snr=float(-coeff[1]/max(sigma[1],1e-12)),rms=float(np.std(resid)),n=int(len(y)))


def evaluate(path,month):
    with np.load(path) as f:
        metas=json.loads(str(f['metas']))
        cs=orbit(metas); z,group=design(metas,f['nuis'],month)
        fits=[fit(y,z,cs,group) for y in f['flux']]
        fit0=fits[0]
        others=[v for v in fits[1:] if v is not None]
        output=dict(field=metas[0]['label'],frames=len(metas),num_controls=len(others),
                    n_blocks=len(np.unique(group)),n_psf_stars=int(f['nstars']),center=fit0)
        if fit0 and others:
            output['empirical_p']=(1+sum(v['snr']>=fit0['snr'] for v in others))/(1+len(others))
            output['control_q99_snr']=float(np.quantile([v['snr'] for v in others],.99))
            output['median_se_heating']=float(np.median([v['se_heating'] for v in others]))
    return output


if __name__=='__main__':
    ap=argparse.ArgumentParser(); ap.add_argument('--field',required=True);ap.add_argument('--month',required=True)
    a=ap.parse_args(); print(json.dumps(evaluate(ROOT/f'data/cache/{a.field}_{a.month}_registered.npz',a.month),indent=2))
