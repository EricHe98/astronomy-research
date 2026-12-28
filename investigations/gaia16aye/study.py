"""Blind controls, independent sky scale and grouped uncertainty tests."""
import numpy as np
from motion import plate, project, ids, bench, tracks, scale_flux
from calibration import limit, SMOOTH, ALL
from lens import PAPER

def matrix(a,tr,point=False):
    v=np.c_[plate(a),tr['free'],tr['R']]
    return np.c_[v,tr['S']] if point else v

def test(a,x,w,theta=3.04,floor=.2):
    """Partial regression of the along-scan shift on a unit-angle track."""
    e=np.hypot(a[:,8],floor)
    z=project(w,x,e)
    r=project(a[:,7],x,e)
    info=np.sum((z/e)**2)
    slope=np.sum((r/e)*(z/e))/info
    resid=r-slope*z
    chi0=np.sum((r/e)**2)
    chi=np.sum((resid/e)**2)
    dof=len(z)-x.shape[1]-1
    return dict(angle=slope,se=info**-.5,gain=chi0-chi,chi=chi,dof=dof,
                fixed=chi+(theta-slope)**2*info,info=info,r=r,z=z,e=e,resid=resid)

def calibrate(d):
    limit()
    orbit=bench(d['benchmark'])
    print('HD 9939 count, plate, fixed shape, ellipse, delta parallax, axes, inc',orbit.round(4))
    assert 1.35<orbit[5]<1.60 and abs(orbit[7]-61.56)<2
    scans=d["forecast"]
    for p in (PAPER,SMOOTH,ALL):
        b,r=scale_flux(scans,d["g"][:,0],p)
        print('G lens fraction, absolute residuals 50/90/100',round(b,5),np.percentile(abs(r),[50,90,100]).round(5))
    b,r=scale_flux(scans,d["g"][:,0],SMOOTH)
    assert abs(b-.22)<.001 and np.percentile(abs(r),90)<.014
    assert np.sum(tracks(scans,SMOOTH)["N"]==5)==7
    out=[]
    for i in range(48):
        a=d[f"field{i}"]
        tr=tracks(a,SMOOTH)
        x=matrix(a,tr)
        # An independently rounded, differently diluted track on actual control
        # scans. Keep every measured outlier and all correlations within a star.
        inject=tracks(a,PAPER,blend=.25,secondary=.08)["combined"]
        rec=[]
        for scale in [0,1.52,3.04,4.56]:
            sim=a.copy()
            sim[:,7]+=scale*inject
            t=test(sim,x,tr["D"])
            rec.append([t["angle"],np.sign(t["angle"])*t["gain"]])
        out.append(rec)
    out=np.array(out)
    for k in range(4):
        ang,gain=out[:,k,:].T
        print('field',k,'angle min/median/max, sd',np.round([ang.min(),np.median(ang),ang.max(),ang.std(ddof=1)],3),'signed gain min/median/max, n>=25',np.round([gain.min(),np.median(gain),gain.max()],2),sum(gain>=25))
    return out

if __name__=='__main__':
    calibrate(np.load('field.npz',allow_pickle=False))
