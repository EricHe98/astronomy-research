"""Independent eclipse clocks from space photometry. Time origin BJD 2455000."""
from sky import *
EPOCH=-46.050817
PERIOD=.4579515
TMIN=PERIOD*1440

def light(name):
    with np.load(ROOT/(name+'.npz'),allow_pickle=False) as z:
        return pd.DataFrame({'t':z['t']/1.e7,'flux':z['ppm']/1.e6,'id':z['id']})

def delay(t,f):
    phase=2*np.pi*(np.asarray(t)-EPOCH)/PERIOD
    n=np.arange(1,9)
    m=np.exp(1j*np.outer(phase,n))
    x=np.c_[np.ones(len(t)),m.real,m.imag]
    p=np.linalg.lstsq(x,f,rcond=None)[0]
    b=p[1:9]+1j*p[9:]
    center=np.angle(-b[1])/2
    clock=lambda a:a*TMIN/(2*np.pi)
    shifts=clock(center+np.angle(-b*np.exp(-1j*center*n))/n)
    def minimum(c):
        return minimize_scalar(lambda x:(b.real@np.cos(n*x)+b.imag@np.sin(n*x)),bounds=(c-.52,c+.52),method="bounded").x
    return np.r_[shifts[1:6:2],clock(minimum(center)),clock(minimum(center+np.pi)-np.pi),abs(b[1])]

def group_times(d):
    rows=[]
    for name,g in d.groupby('id'):
        y=delay(g.t,g.flux)
        rows.append([name,len(g),g.t.mean(),*y])
    return pd.DataFrame(rows,columns='id n t s2 s4 s6 primary secondary amplitude'.split())

def history():
    return pd.read_csv(ROOT/'history.csv')

def benchmark():
    early=history()
    d=light('kepler')
    out=[]
    for j,r in enumerate(early[early.source.str.startswith("Kepler-")].itertuples()):
        h=d[abs(d.t-r.t)<=r.span/2]
        offset=delay(h.t,h.flux)
        shift=(-1)**j*(15+6*j)
        injected=delay(h.t+shift/1440,h.flux)
        out.append([r.t,len(h),r.oc4,*offset,shift,injected[0]-shift-r.oc4])
    return pd.DataFrame(out,columns='t n oc4 s2 s4 s6 primary secondary amplitude injection error'.split())

def predicted(t,p=P,co=C):
    t=np.asarray(t)
    a=2*np.pi*t/p
    return co[0]+co[1]*t+co[2]*t*t+co[3]*np.sin(a)+co[4]*np.cos(a)

def fitlaw(t,y):
    """Unweighted variable projection. Protect against tiny nominal errors shared within a season."""
    from scipy.optimize import minimize_scalar
    t=np.asarray(t);y=np.asarray(y)
    def apply(p,full=False):
        a=2*np.pi*t/p
        z=t/1000
        k=np.c_[np.ones(len(t)),z,z*z,np.sin(a),np.cos(a)]
        b=np.linalg.lstsq(k,y,rcond=None)[0]
        r=y-k@b
        return (b/[1,1000,1e6,1,1],r) if full else r@r
    fit=minimize_scalar(apply,bounds=(3000,7500),method='bounded')
    return fit.x,*apply(fit.x,True)

def spread(n=2048):
    h=history()
    # Move all residuals within a calendar year together (t=0 is June 2009).
    p,b,r=fitlaw(h.t,h.oc4)
    _,g=np.unique(np.floor((h.t+165)/YEAR),return_inverse=True)
    noise=np.random.default_rng(9832227).choice([-1.,1.],(n,g.max()+1))
    draws=[]
    for z in noise:
        per,co,_=fitlaw(h.t,h.oc4-r+r*z[g]*np.sqrt(len(h)/(len(h)-6)))
        draws.append(np.r_[per,co])
    return np.array(draws)

def band(t,draws):
    ts=np.atleast_1d(t)[None,:]
    p,a,b,c,d,e=draws.T[:,:,None] if draws.ndim==2 else draws
    u=2*np.pi*ts/p
    return a+b*ts+c*ts**2+d*np.sin(u)+e*np.cos(u)

def unwrap(clock):
    # The two eclipses exchange depth. Pick a continuous branch, starting on
    # Kepler's absolute cycle count, with no use of the held-out residuals.
    h=clock.copy()
    for key in ('s2','s4','s6','primary','secondary'):
        h[key]=np.unwrap(h[key].to_numpy(),period=TMIN/2)
    return h

def cadence_injection():
    # Transport spot residuals into other orbital phases using a continuous
    # re-sampling of real quarter profiles. Keep time gaps, slow trends and
    # unequal eclipses. Score relative to the historical delays.
    early=history()
    d=light('kepler')
    out=[]
    for j,r in enumerate(early[early.source.str.startswith("Kepler-")].itertuples()):
        h=d[abs(d.t-r.t)<=r.span/2]
        t=h.t.to_numpy()
        f=h.flux.to_numpy()
        for di in (-145,-100,75,140):
            shift=di-r.oc4
            tz=t-shift/1440
            keep=(tz>=t.min())&(tz<=t.max())
            ind=np.searchsorted(t,tz[keep]).clip(1,len(t)-1)
            good=t[ind]-t[ind-1]<.025
            tk=t[keep][good]
            fk=np.interp(tz[keep][good],t,f)
            got=delay(tk,fk)[0]
            out.append([r.t,di,got,got-di])
    return np.array(out)
