"""Physical alternatives for the eclipse and astrometry tests."""
import numpy as np
from scipy.optimize import minimize_scalar, brentq
from dynamics import SYSTEMS
from sky import fit, test, project, plane, deletions, inclination
from injections import physical

def astrometric(k,a,state,ephem,parallax):
    # Jacobi vectors emerge in the same arbitrary sky orientation. Model the
    # outer and inner photocentres using the published Kepler light shares.
    t0,inner,outer,q,Q,rr,f,_,ar,_=SYSTEMS[k]
    unit=ar*695700/149597870.7*parallax
    ai=unit*(inner[0]/outer[0])**(2/3)/(1+Q)**(1/3)
    outer_xy=(f[2]-Q/(1+Q))*state[:,2:]*ai
    inner_xy=(f[1]-(1-f[2])*q/(1+q))*state[:,:2]*ai
    def body(uv):
        x,y=uv.T
        co,si=a[:,1:3].T
        solutions=[]
        for sign in (-1,1):
            cost,b,_=fit(a,[co*x+sign*si*y,si*x-sign*co*y])
            solutions.append([cost,np.hypot(*b[-2:]),sign])
        return min(solutions)
    # Eclipse stress: exclude all crossings inside +/- one nominal contact
    # duration plus two hours. This is a calendar cut rather than a flux cut.
    d=abs(a[:,0,None]-ephem[:,0])
    ok=np.all(d>(2+ephem[:,4])/24,axis=1)
    simple=test(a,k)
    filtertest=test(a[ok],k)
    return np.r_[unit*abs(f[2]-Q/(1+Q)),unit*Q/(1+Q),
                body(outer_xy),body(outer_xy+inner_xy),sum(~ok),filtertest[[1,4,10]],
                test(a,k,extra=[a[:,12]])[[1,4]],test(a,k,agis=True)[[1,4]]]

def physical_rival(records,geo,err):
    # At each actual conjunction preserve the computed radial distance
    # and sky-plane speed. Keep a common inclination for all epochs.
    # The separation at conjunction is r |cos i| to first order.
    from blocks import GROUPS
    from compare import TARGET
    from profiles import fit as measure
    items=[]
    for s,c,b,w,x,y,dt in records:
        g=geo[np.argmin(abs(geo[:,0]-c))]
        items.append((s,measure(x,y[:,0],dt,TARGET)[1],*g[2:]))
    rows=np.array(items)
    def group(values):
        return np.array([np.mean([np.median(values[rows[:,0]==s]) for s in gr]) for gr in GROUPS])
    obs=group(rows[:,1])
    h=sum(SYSTEMS[TARGET][5])
    # Tabulate the FWHM relative to first-to-last contact duration.
    grid=np.linspace(.45,.995,70)
    f=np.array([physical(b,1)[0] for b in grid])
    def chord(b):
        width=48*h*np.sqrt(np.maximum(0,1-b*b))/rows[:,6]
        return group(np.interp(b,grid,f)*width)
    def profile(pred):
        scale=np.sum(obs*pred/err**2)/np.sum((pred/err)**2)
        return np.r_[np.sum(((obs-pred*scale)/err)**2),scale,pred*scale]
    changing=profile(chord(rows[:,2]))
    fixed=profile(np.ones(5))
    def steady(l):
        return profile(chord(rows[:,5]*l/h))
    result=minimize_scalar(lambda l:steady(l)[0],bounds=(.055,.097),method='bounded')
    assert result.success
    fixed_i=steady(result.x)
    # Free uniform rescaling can become unrealistic. Also retain physical scale.
    def abs_cost(l):
        return np.sum(((obs-chord(rows[:,5]*l/h))/err)**2)
    ref=minimize_scalar(abs_cost,bounds=(.055,.097),method='bounded')
    return changing,fixed,fixed_i,np.r_[ref.fun,ref.x,chord(rows[:,5]*ref.x/h)]

def rv_stress(v,x):
    from velocities import covariance
    ref=covariance(v,x)
    z=v[:,3]==1
    err=(v[z,1]-x[z])-np.median(v[z,1]-x[z])
    n=np.where(z)[0][abs(err).argmax()]
    worst=covariance(np.delete(v,n,axis=0),np.delete(x,n))
    return np.r_[v[n,0],err[abs(err).argmax()],worst[2:6]]

if __name__=="__main__":
    from positions import IDS
    from obtain import CACHE
    from calibrate import shift
    for k,p in zip(IDS,[.38646,.662695,2.68680,1.30747]):
        d=np.load(CACHE/f'link{k}.npz')
        a=d['a']
        r=np.load(CACHE/f'orbit{k}.npy')
        r[:,0]+=shift(r[:,0],k,np.load(CACHE/f'coef{k}.npy'))
        print(k,astrometric(k,a,d['sky'],r,p).round(4))
        if d['v'][:,3].sum():print('rv stress',rv_stress(d['v'],d['rv'].sum(axis=1)).round(3))
