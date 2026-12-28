"""Scan geometry in north, east. Coordinates are in milliarcseconds."""
import numpy as np
from lens import NE,delta,geometry,predict,scale,PAPER
import erfa

def plate(a):
    dt=(a[:,0]-7675.)/365.25
    return np.c_[a[:,4:6],a[:,4:6]*dt[:,None],a[:,6]]

def coords(a):
    # Parallax factors encode the Gaia barycentric position. Use its
    # heliocentric projection for the observer displacement.
    hel,bar=erfa.epv00(2450000.,a[:,1])
    sat=a[:,2:4]-(bar['p']-hel['p'])@NE.T
    return delta(a[:,0],sat)

def bench(a):
    e=.10166
    w,node,i=np.deg2rad([313.07,262.29,61.56])
    m=2*np.pi*(a[:,0]-1786.908)/25.208958
    E=m.copy()
    for _ in range(8):E-=(E-e*np.sin(E)-m)/(1-e*np.cos(E))
    xy=np.c_[np.cos(E)-e,np.sqrt(1-e**2)*np.sin(E)]
    uv=xy@np.array([[np.cos(w),np.sin(w)],[-np.sin(w),np.cos(w)]])
    z=uv@np.array([[np.cos(node),np.sin(node)],[-np.cos(i)*np.sin(node),np.cos(i)*np.cos(node)]])
    # Plate-only, fixed geometry, free projected ellipse
    along=np.sum(z*a[:,4:6],axis=1)
    ab=np.column_stack([uv[:,j,None]*a[:,4:6] for j in [0,1]])
    x=plate(a);e=np.hypot(a[:,8],.15)
    def fit(extra):
        b=np.c_[x,extra]/e[:,None]
        y=a[:,7]/e
        v=np.linalg.lstsq(b,y,rcond=None)[0]
        return np.sum((y-b@v)**2),v
    c0=fit(np.zeros(len(a)))[0]
    c1,v=fit(along)
    c2,t=fit(ab)
    mat=t[5:].reshape(2,2)
    axis=np.linalg.svd(mat,compute_uv=False)[0]
    inc=np.degrees(np.arccos(np.linalg.det(mat)/axis**2))
    return np.array([len(a),c0,c1,c2,v[4],v[5],axis,inc])

def scale_flux(a,flux,p):
    mag=predict(a[:,0],coords(a),p)[0]
    # Equal fractional errors. Only the two fluxes, no sky data.
    fit=np.linalg.lstsq(np.c_[mag,np.ones(len(a))]/flux[:,None],np.ones(len(a)),rcond=None)[0]
    residual=2.5*np.log10((fit[0]*mag+fit[1])/flux)
    return fit[1]/fit.sum(),residual

def tracks(a,p,blend=.22,secondary=.15,obsratio=None):
    """Relative to the unlensed linear motion plus parallax of the baseline blend.

    D is the shift from gravitationally deflected images. V is the displacement
    produced simply by reweighting the two positions with observed magnification.
    L is the orbital motion of the lens photocenter with respect to its COM.
    """
    t=a[:,0]
    mag,d,n,u,r=predict(t,coords(a),p)
    lens=blend/(mag*(1-blend)+blend) if obsratio is None else blend/obsratio
    source=1-lens
    def dot(v):
        return np.sum(v*a[:,4:6],axis=1)
    delta=blend-lens
    gravity=source[:,None]*d
    motion=delta[:,None]*u
    orbit=lens[:,None]*(secondary-p[6]/(1+p[6]))*r
    single=u/(np.sum(u*u,axis=1)+2)[:,None]*source[:,None]
    return dict(A=mag,N=n,D=dot(gravity),V=dot(motion),L=dot(orbit),S=dot(single),free=delta[:,None]*plate(a),
                east=gravity[:,1],north=gravity[:,0],R=dot(lens[:,None]*r),combined=dot(gravity+motion+orbit))

def ids(t,gap=1.):
    return np.cumsum(np.r_[True,np.diff(t)>gap])-1

def rms(v):
    return np.mean(v*v)**.5

def regress(y,x,e):
    v=np.linalg.lstsq(x/e[:,None],y/e,rcond=None)[0]
    resid=y-x@v
    return np.sum((resid/e)**2),v,resid

def project(y,x,e):
    return y-x@np.linalg.lstsq(x/e[:,None],y/e,rcond=None)[0]

def summary(a,track,floor=.2,scatter=None):
    y=a[:,7]
    e=np.hypot(a[:,8],floor) if scatter is None else scatter
    base=plate(a);extra=track["free"]
    def test(M,w):
        z=project(w,M,e)
        resid=project(y,M,e)
        norm=np.linalg.norm(z/e)
        coef=(z/e)@(resid/e)/norm**2
        r=resid-coef*z
        return np.array([np.sum((resid/e)**2),coef,1/norm,(coef*norm)**2,np.sum((r/e)**2),rms(r)])
    basic=np.c_[base,extra,track["R"]]
    return dict(absolute=test(base,track["combined"]),light=test(base,track["V"]+track["L"]),
                fixedpath=test(base,track["V"]+track["L"]+track["S"]),freeblend=test(basic,track["D"]),
                freepoint=test(np.c_[basic,track["S"]],track["D"]))
