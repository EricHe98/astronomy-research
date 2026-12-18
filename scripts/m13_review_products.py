"""Export phase curves, resolution comparison, source maps and HST overlay."""
import argparse
import hashlib
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import ndimage

from m13_reduce import ROOT,HALF,T0,PERIOD,flux_series
from m13_validation import load,modulation_patch
from m13_orbit import fit,independent_columns


def corrected_curve(y,z,cs):
    ok=np.isfinite(y); model=np.column_stack([z,cs]); beta=np.linalg.lstsq(model[ok],y[ok],rcond=None)[0]
    return y-z@beta[:-2],beta[-2:]


def time_average(y,cs,ph,weights,group):
    ok=np.isfinite(y)
    def pairfit(X,v):
        coeff=np.linalg.lstsq(np.column_stack([np.ones(len(v)),X]),v,rcond=None)[0][1:]
        return dict(amp_uJy=float(np.linalg.norm(coeff)),phase=float(np.arctan2(coeff[1],coeff[0])/(2*np.pi)%1))
    av=[]
    for j in np.unique(group):
        keep=ok&(group==j);w=weights[keep]
        vec=np.average(cs[keep],weights=w,axis=0)
        center=np.mean(np.unwrap(ph[keep]*2*np.pi))
        av.append([j,w.size,np.average(y[keep],weights=w),*vec,np.cos(center),np.sin(center)])
    tab=pd.DataFrame(av,columns=['visit_index','valid_n','avg_flux_uJy','cos_integrated','sin_integrated','cos_midpoint','sin_midpoint'])
    tab.to_csv(ROOT/'evidence/m13_nov_temporal_bins.csv',index=False)
    return dict(unbinned=pairfit(cs[ok],y[ok]),eight_integrated=pairfit(tab.iloc[:,3:5],tab.avg_flux_uJy),
                eight_midpoint=pairfit(tab.iloc[:,5:7],tab.avg_flux_uJy),
                mean_visit_response=float(np.hypot(tab.cos_integrated,tab.sin_integrated).mean()),
                model='Common constant and orbital terms only at both resolutions')


def reports(month):
    a,ms,z,g,cs=load('G',month);y=a['flux'][0];ok=np.isfinite(y)
    phase=((np.array([m['bmjd_tdb'] for m in ms])-T0)/PERIOD)%1
    curve,beta=corrected_curve(y,z,cs)
    t=pd.DataFrame([dict(dataset=m['dataset'],bmjd_tdb=m['bmjd_tdb'],phase=p,flux_uJy=f,
                         nuisance_corrected_uJy=v,reg_dx=m['reg_dx'],reg_dy=m['reg_dy'],reg_scatter_pix=m['reg_rms'],
                         exposure_s=m['effective_s'],version=m['source_version'],header_sha256=m['header_sha256'],
                         science_cutout_sha256=m['cutout_sha256']['data']) for m,p,f,v in zip(ms,phase,y,curve)])
    t.to_csv(ROOT/f'evidence/m13_G_{month}_lightcurve.csv',index=False)
    all_ctrl=[]
    for xy,f in zip(a['xy'][1:],a['flux'][1:]):
        v=fit(f,z,cs,g)
        if v:all_ctrl.append(dict(grid_x=int(xy[0]),grid_y=int(xy[1]),**v))
    pd.DataFrame(all_ctrl).to_csv(ROOT/f'evidence/m13_G_{month}_controls.csv',index=False)
    sense,err=modulation_patch(a,z,cs,g,np.ones(len(ms),bool))
    diag=json.loads((ROOT/f'evidence/m13_G_{month}_fit.json').read_text())
    dr=np.array(diag['centroid_xy_pix']); gaia_file='m13_pilot.json' if month=='10' else 'm13_nov_gaia.json'
    offset=np.array(json.loads((ROOT/'evidence'/gaia_file).read_text())['median_delta_xy_pix'])
    aligned=a['plate']@(dr-offset)
    hst=pd.read_csv(ROOT/'evidence/m13_hugs_neighbors.csv');hxy=hst[['east_arcsec','north_arcsec']].to_numpy()
    sky_cov=a['plate']@np.array(diag['centroid_cov_pix2'])@a['plate'].T
    hst_offsets=hxy-aligned
    md=np.sqrt(np.sum((hst_offsets@np.linalg.inv(sky_cov))*hst_offsets,axis=1))
    # External spatial model. Resolve the closest optically bright neighbors
    # using their published Hubble positions, apart from the Roman peak list.
    sel=hst[(hst.separation_arcsec<.62)&(hst.f814w<22.5)&(hst.f814w>0)]
    fixed=np.linalg.solve(a['plate'],sel[['east_arcsec','north_arcsec']].to_numpy().T).T+HALF+offset
    hcurve=flux_series(a['cube'],a['ref'],a['psf'],*(np.array([HALF,HALF])+offset),fixed)
    summary=dict(n_images=len(ms),n_flux=int(ok.sum()),occupied_phase_tenths=int(len(np.unique(np.floor(phase[ok]*10)))),
                 phase_span_orbits=float(np.ptp(t.bmjd_tdb)/PERIOD),centroid_offset_east_north_mas=(aligned*1000).tolist(),
                 centroid_distance_mas=float(np.linalg.norm(aligned)*1000),hst_nearest_distance_arcsec=float(np.linalg.norm(hst_offsets,axis=1).min()),
                 nearest_hst_mahalanobis=float(np.min(md)),alternate_hst_neighbor_fit=fit(hcurve,z,cs,g),hst_neighbor_ids=sel.id.tolist(),
                 calibration_fraction_median=float(np.median([m['photom_err']/m['photom'] for m in ms])))
    if month=='11':
        summary['temporal_comparison']=time_average(y,cs,phase,t.exposure_s.to_numpy(),g)
        summaries=[]
        for grp in np.unique(g):
            subset=g==grp
            # A separate fit in each visit using local comparison trends, so
            # the effect of within-visit variability can be inspected directly.
            zz=independent_columns(np.column_stack([np.ones(subset.sum()),a['nuis'][subset,1:5]]))
            obs=y[subset]; valid=np.isfinite(obs)
            coef=np.linalg.lstsq(np.column_stack([zz,cs[subset]])[valid],obs[valid],rcond=None)[0][-2:]
            summaries.append(dict(visit=str(ms[np.flatnonzero(subset)[0]]['dataset'].split('_')[0]),valid=int(valid.sum()),heating=float(-coef[1]),cos=float(coef[0])))
        summary['separate_visit_fits']=summaries
    (ROOT/f'evidence/m13_G_{month}_review.json').write_text(json.dumps(summary,indent=2)+'\n')
    return phase,curve,beta,sense,diag,a['plate'],hxy


def figures():
    fig,axes=plt.subplots(2,2,figsize=(10,7),gridspec_kw={'width_ratios':[1.8,1]},layout='constrained')
    for row,(month,name) in enumerate([('10','October · WFI02'),('11','November · WFI14')]):
        ph,y,beta,im,diag,plate,hxy=reports(month);ax,sky=axes[row]
        ax.scatter(ph,y,s=7,alpha=.25,c='#46617c',linewidths=0)
        grid=np.linspace(0,1,200);ax.plot(grid,np.cos(2*np.pi*grid)*beta[0]+np.sin(2*np.pi*grid)*beta[1],c='#a34122')
        bins=np.arange(10);means=[np.nanmean(y[(ph*10).astype(int)==i]) for i in bins];ax.scatter((bins+.5)/10,means,s=24,c='black',zorder=3)
        ax.axvline(.75,lw=1,color='#666666',ls='--'); ax.set(xlim=(0,1),xlabel='Radio orbital phase',ylabel='Differential flux (µJy)',title=name)
        radius=im.shape[0]//2
        s=sky.imshow(im,origin='lower',extent=[-radius-.5,radius+.5,-radius-.5,radius+.5],cmap='RdBu_r',
                     vmin=-np.nanmax(abs(im)),vmax=np.nanmax(abs(im)),interpolation='nearest')
        stars=np.linalg.solve(plate,hxy.T).T;inside=np.all(abs(stars)<=radius,axis=1)
        sky.scatter(*stars[inside].T,marker='o',facecolors='none',edgecolors='#555555',s=20,label='Hubble star');sky.scatter(0,0,marker='+',c='black',s=85,label='Radio position')
        sky.set(xlabel='Detector offset (pixels)',ylabel='Detector offset (pixels)',title='In-phase flux per pixel');fig.colorbar(s,ax=sky,label='µJy')
        if row==0:sky.legend(loc='upper right',fontsize=7,framealpha=.85)
    fig.savefig(ROOT/'evidence/m13_two_epoch_orbit.png',dpi=180);plt.close(fig)


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--october-only',action='store_true');args=ap.parse_args()
    if args.october_only:reports('10')
    else:figures()
