"""ASAS-SN camera network, direct fit in flux. BJD 2455000 + t."""
from timing import *
from orbit import ltte
from scipy.linalg import lstsq
def loadground():
    d=pd.read_csv(ROOT/'asas.csv.gz')
    d=d[(d.quality==0)&np.isfinite(d.flux+d.flux_err+d.bjd)&(d.flux_err>0)].copy()
    d['t']=d.bjd-2455000
    d['year']=2009+np.floor((d.t+165)/YEAR).astype(int)
    return d

def poly(t,m):
    return np.polynomial.legendre.legvander((t-4000)/2400,m)
def fit_ground(d,m=4,amplitude=None,byseason=True):
    t=d.t.to_numpy()
    f=d.flux.to_numpy()
    weight=1/d.flux_err.to_numpy()
    orbit=ltte(t)
    band=(d.band=='V').to_numpy(float)
    yr=d.year.astype(str)
    cats=pd.get_dummies(yr+d.camera if byseason else d.camera,dtype=float).to_numpy()
    spots=pd.get_dummies(yr+d.band if byseason else d.band,dtype=float).to_numpy()
    # Seed only the slow trend at roughly the observed scale. No orbit in seed.
    Z=np.c_[poly(t,m),band]
    initial= -120-.05*(t-4000)
    if amplitude is None:Z=np.c_[Z,orbit]
    const=0 if amplitude is None else amplitude*orbit
    b=np.linalg.lstsq(Z,initial,rcond=None)[0]
    def model(b):
        ph=2*np.pi*((t-EPOCH)/PERIOD-(Z@b+const)/TMIN)
        harmonics=np.arange(1,9)
        arg=ph[:,None]*harmonics
        cos=np.cos(arg)
        sin=np.sin(arg)
        # Free mean per camera / season and free odd wave and double-wave amplitude.
        # Only one second-harmonic phase per band. Higher harmonics free per band.
        band2=np.c_[band,1-band]
        basis=[cats]
        deriv=[np.zeros_like(cats)]
        for j,n in enumerate(harmonics):
            block=spots if n<=2 else band2
            basis.append(block*cos[:,j,None])
            deriv.append(block*n*sin[:,j,None])
            if n!=2:
                basis.append(block*sin[:,j,None])
                deriv.append(-block*n*cos[:,j,None])
        x=np.column_stack(basis)*weight[:,None]
        dx=np.column_stack(deriv)*weight[:,None]*2*np.pi/TMIN
        y=f*weight
        coef=lstsq(x,y,lapack_driver='gelsy')[0]
        r=y-x@coef
        slope=dx@coef
        return x,r,slope
    for it in range(25):
        x,r,slope=model(b)
        dx=Z*slope[:,None]
        delta=lstsq(np.c_[dx,x],r,lapack_driver='gelsy')[0][:len(b)]
        b+=delta
        if abs(delta).max()<1e-5:break
    else: raise ValueError('clock did not settle')
    x,r,slope=model(b)
    return dict(b=b,cost=r@r,r=r,t=t,trend=Z@b+const,slope=slope,x=x,z=Z)
