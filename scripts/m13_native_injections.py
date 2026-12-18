"""Inject a variable empirical PSF at matched field positions on the native grid.

Replay the frozen registration, pixel masks, reference subtraction, PSF fit
and time regression. Astrometric transforms and comparison trends are fixed
from their measured values. The PSF comes from a separate sky field.
"""
import json
import numpy as np
import pandas as pd
from scipy import ndimage
from m13_reduce import ROOT,HALF,project,psf_template,flux_series,orbit
from m13_orbit import fit
from m13_validation import load,exact_block_p,localize


def localization_trial(sim,psf,near,z,cs,g):
    def center(use):
        coef=np.full((11,11),np.nan);err=coef.copy()
        for iy,ix in np.ndindex(11,11):
            f=fit(sim[use,iy+1,ix+1],z[use],cs[use],g[use])
            if f:coef[iy,ix]=f['heating'];err[iy,ix]=max(.0004,f['se_heating'])
        return localize(coef,err,psf,near+HALF)
    best=center(np.ones(len(g),dtype=bool))
    jack=np.array([center(g!=v) for v in np.unique(g)])
    cov=np.cov(jack.T,ddof=0)*(len(jack)-1)+np.eye(2)*.15**2
    dist=np.hypot(*near.T); close=near[np.argmin(np.where(dist>1.6,dist,np.inf))]
    major=float(np.sqrt(5.991*max(np.linalg.eigvalsh(cov))))
    passing=np.linalg.norm(best)<.75 and best@np.linalg.solve(cov,best)<5.991 and major<.5*np.linalg.norm(close)
    yy,xx=np.mgrid[-6:7,-6:7];mask=(np.hypot(xx,yy)<=1.75)&(np.hypot(xx-close[0],yy-close[1])>1)
    mean=np.nanmedian(sim,axis=0)
    aperture=fit(np.sum((sim-mean)[:,mask],axis=1),z,cs,g)
    return bool(passing and aperture and aperture['heating']>0 and .6<=aperture['phase']<=.9),float(np.linalg.norm(best)),major


def controls(a):
    def environment(x,y):
        ds=np.hypot(*(a['neighbors']-[x,y]).T)
        k=np.argmin(ds)
        nx,ny=np.rint(a['neighbors'][k]).astype(int)
        bg=np.nanmedian(a['ref'][y-2:y+3,x-2:x+3]); peak=a['ref'][ny,nx]
        return np.array([np.log(max(.01,bg)),np.log(max(.1,ds[k])),np.log(max(.01,peak))])
    true=environment(HALF,HALF)
    ranks=[]
    for i,(x,y) in enumerate(a['xy'][1:],1):
        e=environment(x,y)
        if np.isfinite(e).all() and np.isfinite(a['flux'][i]).mean()>.85:
            ranks.append((np.linalg.norm((e-true)*[1,1.4,.6]),i))
    return [i for _,i in sorted(ranks)[:24]]


def control_psfs():
    psfs=[]; times=[]
    for p in sorted((ROOT/'data/cache/stamps').glob('Gcontrol_97_r0105502*_wfi14_f146.npz')):
        with np.load(p) as f:
            m=json.loads(str(f['metadata'])); d=f['data']*m['photom']*m['pixel_area_sr']*1e12
            d[(f['dq']&3)!=0]=np.nan
            try: k,_=psf_template(d,subset=1)
            except ValueError:continue
            psfs.append(k);times.append(m['bmjd_tdb'])
    return np.array(times),psfs


def native_responses(a,metas,indices):
    times,psfs=control_psfs(); n=len(metas)
    response=np.zeros((len(indices),n,13,13),dtype=np.float32)
    gy,gx=np.mgrid[-6:7,-6:7]; ny,nx=np.mgrid[-13:14,-13:14]
    for j,m in enumerate(metas):
        with np.load(ROOT/f'data/cache/stamps/G_97_{m["dataset"]}.npz') as f:
            valid=np.isfinite(f['data'])&np.isfinite(f['err'])&(f['err']>0)&((f['dq']&3)==0)
        mat=np.linalg.solve(m['plate'],a['plate']); orig=np.array([m['x']-m['x0'],m['y']-m['y0']]); reg=np.array([m['reg_dx'],m['reg_dy']])
        psf=psfs[np.argmin(abs(times-m['bmjd_tdb']))]
        for k,i in enumerate(indices):
            pix=orig+mat@(a['xy'][i]-HALF+reg); ix,iy=np.rint(pix).astype(int)
            dx,dy=ix+nx-pix[0],iy+ny-pix[1]
            unit=ndimage.map_coordinates(psf,[6+dy,6+dx],order=3,mode='constant')
            unit/=unit[np.hypot(dx,dy)<=5].sum()
            # Missing samples outside the stamp cannot enter the local fit.
            padded=np.pad(valid,13,mode='constant');mask=padded[iy:iy+27,ix:ix+27]
            if mask.shape!=(27,27):raise ValueError('Artificial star too close to stamp edge')
            mapped=(mat@np.stack([gx.ravel(),gy.ravel()])).reshape(2,13,13)+(pix-[ix-13,iy-13])[:,None,None]
            response[k,j]=project(unit,mask,mapped)
    return response


def main():
    a,metas,z,groups,cs=load('G','11');indices=controls(a)
    unit=native_responses(a,metas,indices)
    fits=[fit(y,z,cs,groups) for y in a['flux'][1:]]
    snr=np.array([f['snr'] for f in fits if f]); rows=[]; spatial=[]
    for k,i in enumerate(indices):
        x,y=a['xy'][i];patch=a['cube'][:,y-6:y+7,x-6:x+7]
        for phase in [.70,.75,.80]:
            wave=cs@np.array([np.cos(2*np.pi*phase),np.sin(2*np.pi*phase)])
            for amp in [.02,.04,.07,.10,.15]:
                sim=patch+((1+wave)*amp)[:,None,None]*unit[k]
                lc=flux_series(sim,np.nanmedian(sim,axis=0),a['psf'],6,6,a['neighbors']-[x-6,y-6])
                result=fit(lc,z,cs,groups)
                ok=False
                if result:
                    rank_p=(1+np.sum(snr>=result['snr']))/(1+len(snr))
                    ok=(result['n']>=.8*728 and result['snr']>3.151 and rank_p<.01 and
                        exact_block_p(lc,z,cs,groups)<.01 and .65<=result['phase']<=.85)
                rows.append(dict(site=i,x=x,y=y,input_amp=amp,input_phase=phase,photometric_pass=bool(ok),
                                 fitted_amp=result['amp'] if result else np.nan,fitted_phase=result['phase'] if result else np.nan))
                if k<8 and phase==.75 and amp in [.07,.10]:
                    try:
                        loc,shift,major=localization_trial(sim,a['psf'],a['neighbors']-[x,y],z,cs,groups)
                    except (ValueError,np.linalg.LinAlgError):loc,shift,major=False,np.nan,np.nan
                    both=fit(lc,np.column_stack([z,orbit(metas,period=.1205237188/2)]),cs,groups)
                    spatial.append(dict(site=i,input_amp=amp,photometric_pass=bool(ok),centroid_shift_pix=shift,
                                        major95_pix=major,full_pass=bool(ok and loc and both and both['heating']>0)))
    table=pd.DataFrame(rows);table.to_csv(ROOT/'evidence/m13_nov_native_injections.csv',index=False)
    pd.DataFrame(spatial).to_csv(ROOT/'evidence/m13_nov_spatial_injections.csv',index=False)
    print(table.groupby('input_amp').photometric_pass.agg(['sum','count','mean']).to_string())


if __name__=='__main__':main()
