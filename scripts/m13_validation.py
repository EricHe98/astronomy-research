"""Blind control calibration and fixed diagnostics for the M13G orbital test."""
import argparse
import itertools
import json

import numpy as np
from scipy import ndimage,optimize

from m13_orbit import design,fit,independent_columns
from m13_reduce import ROOT,HALF,GRID,orbit,psf_template,flux_series


def exact_block_p(y,z,cs,group):
    good=np.isfinite(y)
    y=y[good]; cs=cs[good]; group=group[good]
    q=np.linalg.qr(independent_columns(np.column_stack([z[good],cs[:,0]])))[0]
    yr=y-q@(q.T@y)
    h=-cs[:,1]; h-=q@(q.T@h)
    scores=np.array([np.sum(yr[group==g]*h[group==g]) for g in np.unique(group)])
    if len(scores)>12: return None
    signs=np.array(list(itertools.product((-1,1),repeat=len(scores))))
    return float(np.mean(signs@scores>=scores.sum()-1e-12))


def load(field,month):
    with np.load(ROOT/f'data/cache/{field}_{month}_registered.npz') as f:
        a={k:f[k] for k in f.files}
    metas=json.loads(str(a['metas']))
    z,group=design(metas,a['nuis'],month)
    return a,metas,z,group,orbit(metas)


def calibrate():
    a,metas,z,g,cs=load('Gcontrol','11')
    psf,_=psf_template(a['ref'],subset=1)
    fits=[fit(y,z,cs,g) for y in a['flux']]
    # Restrict sensitivity estimates to environments similar to October G:
    # comparable local median surface brightness and a resolved close neighbor.
    positions=[]
    for i,((x,y),f) in enumerate(zip(a['xy'],fits)):
        dist=np.min(np.hypot(*(a['neighbors']-[x,y]).T))
        brightness=np.nanmedian(a['ref'][y-2:y+3,x-2:x+3])
        if f and 1.6<=dist<=4.0 and .18<=brightness<=.9:
            positions.append(i)
    nulls=np.array([f['snr'] for f in fits if f])
    limit=np.quantile(nulls,.995)
    # Inject into real registered pixels. Reference subtraction, local PSF
    # deblending, mask-dependent weights and the time fit are repeated. The
    # injection uses a PSF from an alternating subset of empirical stars.
    trials=[]
    for i in positions[::max(1,len(positions)//24)]:
        x,y=a['xy'][i]
        patch=a['cube'][:,y-6:y+7,x-6:x+7].copy()
        for phase in (.70,.75,.80):
            wave=cs@np.array([np.cos(2*np.pi*phase),np.sin(2*np.pi*phase)])
            for amplitude in (.04,.07,.10,.15,.22):
                injected=patch+((1+wave)*amplitude)[:,None,None]*psf
                ref=np.nanmedian(injected,axis=0)
                lc=flux_series(injected,ref,a['psf'],6,6,a['neighbors']-[x-6,y-6])
                result=fit(lc,z,cs,g)
                if not result:
                    trials.append([i,phase,amplitude,False,None]); continue
                passed=(result['snr']>limit and .65<=result['phase']<=.85 and exact_block_p(lc,z,cs,g)<=.01)
                trials.append([i,phase,amplitude,bool(passed),result['amp']])
    counts={str(amp):[sum(row[3] for row in trials if row[2]==amp),sum(row[2]==amp for row in trials)] for amp in [.04,.07,.10,.15,.22]}
    out=dict(field='16 arcsec east of G',frames=len(metas),visits=len(np.unique(g)),
             qualified_control_positions=len(positions),n_unique_injected=len(set(t[0] for t in trials)),
             null_q995=float(limit),amplitude_recovered_and_total=counts,
             phases=[.70,.75,.80],trials=trials)
    (ROOT/'evidence/m13_control_injections.json').write_text(json.dumps(out,indent=1)+'\n')
    print({k:v for k,v in out.items() if k!='trials'})


def modulation_patch(a,z,cs,g,use):
    half=5; size=half*2+1
    patch=a['cube'][use,HALF-half:HALF+half+1,HALF-half:HALF+half+1].reshape(use.sum(),-1)
    coeff=np.full(size**2,np.nan); error=np.full(size**2,np.nan)
    for i,y in enumerate(patch.T):
        f=fit(y,z[use],cs[use],g[use])
        if f:
            coeff[i]=f['heating'];error[i]=max(f['se_heating'],.0004)
    return coeff.reshape(size,size),error.reshape(size,size)


def localize(signal,error,psf,neighbors):
    gy,gx=np.indices(signal.shape)-signal.shape[0]//2
    mask=np.isfinite(signal+error)
    gy,gx=gy[mask],gx[mask]; sig=signal[mask]; err=error[mask]
    local=neighbors-HALF
    local=local[(np.hypot(*local.T)>1.6)&(np.hypot(*local.T)<6.5)]
    def profile(x,y):
        return ndimage.map_coordinates(psf,[6+gy-y,6+gx-x],order=3,mode='constant')
    nuisance=[profile(x,y) for x,y in local]+[np.ones(len(sig)),gx,gy]
    def resid(c):
        d=np.column_stack([profile(*c),*nuisance])/err[:,None]
        return sig/err-d@np.linalg.lstsq(d,sig/err,rcond=None)[0]
    return optimize.least_squares(resid,[0,0],bounds=(-1.5,1.5)).x


def diagnostics(field,month):
    a,ms,z,g,cs=load(field,month)
    main=fit(a['flux'][0],z,cs,g)
    if not main:
        raise ValueError('Insufficient primary photometry')
    controls=[fit(y,z,cs,g) for y in a['flux'][1:]]
    controls=[v for v in controls if v is not None]
    ep=(1+sum(v['snr']>=main['snr'] for v in controls))/(1+len(controls))
    use=np.ones(len(ms),dtype=bool)
    signal,error=modulation_patch(a,z,cs,g,use)
    center=localize(signal,error,a['psf'],a['neighbors'])
    jack=[]
    for j in np.unique(g):
        s,e=modulation_patch(a,z,cs,g,g!=j)
        jack.append(localize(s,e,a['psf'],a['neighbors']))
    jack=np.array(jack)
    covariance=np.cov(jack.T,ddof=0)*(len(jack)-1)+.15**2*np.eye(2)
    # Second, geometry-defined extraction directly sums the pixel differences
    # in an aperture and suppresses the nearest star's core.
    near=a['neighbors']-HALF; near=near[np.hypot(*near.T)>1.6]; close=near[np.argmin(np.hypot(*near.T))]
    aperture=(np.hypot(*GRID)<=1.75)&(np.hypot(GRID[0]-close[0],GRID[1]-close[1])>1.)
    d=(a['cube']-a['ref'])[:,aperture]
    alt=np.sum(d,axis=1)
    harmonic=orbit(ms,period=.1205237188/2)
    out=dict(primary=main,controls=len(controls),empirical_p=ep,block_sign_p=exact_block_p(a['flux'][0],z,cs,g),
             centroid_xy_pix=center.tolist(),centroid_cov_pix2=covariance.tolist(),
             centroid_mahalanobis2=float(center@np.linalg.solve(covariance,center)),
             centroid_major95_pix=float(np.sqrt(5.991*np.max(np.linalg.eigvalsh(covariance)))),
             nearest_neighbor_xy_pix=close.tolist(),difference_aperture=fit(alt,z,cs,g),
             orbital_with_second_harmonic=fit(a['flux'][0],np.column_stack([z,harmonic]),cs,g),
             second_with_orbital=fit(a['flux'][0],np.column_stack([z,cs]),harmonic,g),
             shifted_periods={str(factor):fit(a['flux'][0],z,orbit(ms,.1205237188*factor),g) for factor in (.8,1.2)},
             n_psf_stars=int(a['nstars']),n_visits_or_hour_blocks=len(np.unique(g)),
             loo_phase=[fit(a['flux'][0][g!=j],z[g!=j],cs[g!=j],g[g!=j])['phase'] for j in np.unique(g)])
    (ROOT/f'evidence/m13_{field}_{month}_fit.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['calibrate','diagnostics'])
    p.add_argument('--field',default='G');p.add_argument('--month',default='10')
    a=p.parse_args()
    if a.mode=='calibrate': calibrate()
    else: diagnostics(a.field,a.month)
